!+
! Module fel_timer_mod
!
! Wall clock time of a run, accumulated per phase and printed in the footer. The phases
! partition the walk. Every timed region belongs to exactly one phase, so the fractions
! sum to the walk. The leftover gets its own row, named unaccounted.
!
! The timers sit at region boundaries and never inside a parallel loop. A clock call
! inside the slice loop would time the loop it perturbs. The phases that interleave
! per slice (the deposit against its FFT, the field gather against the RK4) come from a
! sampling profiler instead. docs/performance.md gives that split beside this one.
!
! The seconds of the threads are the one exception. A loop over slices reads the clock
! at the two ends of a slice, sums the differences over its threads in a reduction, and
! hands the sum to fel_timer_add_threads. That sum divided by the seconds of the phase
! and by the number of threads is the share of the threads that the loop kept at work.
! The two clock calls are per slice and not per particle. Four parts of two phases are
! summed over the threads in the same way (fel_timer_add_part): the deposit and the
! transforms of the field solve, and the stats record's passes over the field planes
! and its reductions of the field. Each adds two clock calls per slice or per transform.
!
! One loop serves two phases. Where a stats record follows a step, the threads of the
! field solve also take the reductions of the stats record over the plane they have just
! solved (fel_field_stat_take). The seconds of those reductions are summed over the
! threads as above, and their mean over the threads is taken from the phase of the field
! solve and given to the phase of the stats record (fel_timer_move). The time that the
! loop waited for its slowest thread stays with the field solve.
!
! A loop over slices lasts as long as its slowest thread. For the field solve the
! seconds of each thread are kept apart for the length of a step
! (fel_timer_step_threads). The seconds of the slowest thread less the mean of the
! threads, summed over the steps, are the time that the loop waited, and the stats file
! records it. The seconds of a thread are those of everything it did in the loop, the
! reductions for the stats record included. Where the environment variable LUCIFER_THREAD_TIMES names a file, that
! file receives the seconds of each thread for every step, which is the record from
! which a thread that is late at every step is told from threads that are late in turn.
!
! The spans are wall clocks beside the phases (fel_span_tic, fel_span_toc). Three of them
! hold the run outside the walk: the setup before it, and the stats file and the pulse
! file after it. With the four clocks of the program, of the beam and the field before
! the walk and after it, they account for the run less its walk. The others divide the
! escape bank: its drain inside the slippage phase, and its part of the finish of the
! pulse file. A span is opened and closed outside every parallel region, as a phase is.
!
! The timers are always on. Each region costs two system_clock calls against
! milliseconds of work, which is below the run-to-run spread in docs/performance.md.
!
! State is module level, like the FFT plan cache and the field-solve kernel cache. The
! phases accumulate from fel_timer_reset, so a driver walking the lattice twice sees the
! total of both walks. Nothing here is read by anything but the report, so the numbers
! never enter the physics. lucifer_smoke_test checks this: two walks in one process
! must agree bit for bit with two processes.
!
! Note: An embedding program that never calls fel_timer_reset gets no table and no
! error. The clock rate is then zero and fel_timer_write returns at once. An error
! return can leave a phase open. That is harmless since a failed run prints no footer.
!-

module fel_timer_mod

use precision_def
use output_mod

implicit none

! The phases, in print order and grouped by where they act. fel_t_walk$ = 0 is the whole
! walk and is the denominator. It is not a leaf.

integer, parameter :: fel_t_walk$ = 0

integer, parameter :: fel_t_und_prep$ = 1        ! Per-step serial prep: plans, kernel cache.
integer, parameter :: fel_t_sc_profile$ = 2      ! The long-range space-charge profile.
integer, parameter :: fel_t_particles$ = 3       ! Transverse maps, RK4, per-slice wake.
integer, parameter :: fel_t_source$ = 4          ! The coherent source prep and kappa fit.
integer, parameter :: fel_t_solve$ = 5           ! Deposit and field solve, per slice.
integer, parameter :: fel_t_unavg$ = 6           ! The unaveraged step, whole.

integer, parameter :: fel_t_slippage$ = 7        ! The slippage rotation and the escape bank.
integer, parameter :: fel_t_radiation$ = 8       ! Spontaneous radiation inside FEL elements.
integer, parameter :: fel_t_migration$ = 9       ! Slice migration and its wake recompute.
integer, parameter :: fel_t_wake$ = 10           ! Whole-window wake kicks.

integer, parameter :: fel_t_seam$ = 11           ! The Bmad-model interlude's slice tracking.
integer, parameter :: fel_t_drift$ = 12          ! The field's drift through a break.
integer, parameter :: fel_t_gen_int$ = 13        ! The transcribed Genesis interlude.

integer, parameter :: fel_t_stats$ = 14          ! The stats record, the diag and ledger rows.
integer, parameter :: fel_t_ele_end$ = 15        ! The element-end bunch parameters.
integer, parameter :: fel_t_dumps$ = 16          ! Mid-run beam and field dumps.

integer, parameter :: fel_t_device$ = 17         ! The resident device step, whole.

integer, parameter :: fel_t_n$ = 17

! The parts of a phase whose seconds are summed over the threads beside the sum of the
! phase's loop (fel_timer_add_part).

integer, parameter :: fel_tp_deposit$ = 1        ! Field solve: the source array zeroed and filled.
integer, parameter :: fel_tp_transform$ = 2      ! Field solve: the transforms of a slice.
integer, parameter :: fel_tp_stats_field$ = 3    ! Stats record: the passes over a slice's planes.
integer, parameter :: fel_tp_stats_reduce$ = 4   ! Stats record: the reductions of the field.

integer, parameter :: fel_tp_n$ = 4

character(20), parameter :: fel_phase_name(0:fel_t_n$) = [character(20) :: &
      'walk total', &
      'undulator prep', 'space charge', 'particle push', 'coherent source', &
      'field solve', 'unaveraged step', &
      'slippage', 'radiation', 'migration', 'wake', &
      'seam interlude', 'field drift', 'genesis interlude', &
      'stats and diag', 'element end', 'dumps', 'device step']

! The spans, wall clocks that are not phases of the walk. The first three are the run
! outside the walk and outside the clocks of the program (init_beam, init_field,
! final_beam, final_field). The others are parts of the slippage phase and of the
! finish of the pulse file, and are counted in those.

integer, parameter :: fel_ts_setup$ = 1          ! Before the walk, outside init_beam and init_field.
integer, parameter :: fel_ts_stats_file$ = 2     ! After the walk: the stats file written.
integer, parameter :: fel_ts_final_pulse$ = 3    ! After the walk: the pulse and escaped files finished.
integer, parameter :: fel_ts_bank$ = 4           ! Slippage: the drain of the escape bank, whole.
integer, parameter :: fel_ts_bank_moments$ = 5   ! Of the drain: the moments of the planes.
integer, parameter :: fel_ts_bank_write$ = 6     ! Of the drain: the planes written.
integer, parameter :: fel_ts_pulse_read$ = 7     ! Of the finish: the banked planes read.
integer, parameter :: fel_ts_pulse_drift$ = 8    ! Of the finish: the banked planes drifted to the exit.
integer, parameter :: fel_ts_pulse_write$ = 9    ! Of the finish: the planes written.
integer, parameter :: fel_ts_pulse_group$ = 10   ! Of the finish: the group of the rows and the close.

integer, parameter :: fel_ts_n$ = 10

character(20), parameter :: fel_span_name(fel_ts_n$) = [character(20) :: &
      'setup', 'stats_file', 'final_pulse', 'bank', 'bank_moments', 'bank_write', &
      'final_pulse_read', 'final_pulse_drift', 'final_pulse_write', 'final_pulse_group']

integer(8), private :: t_open(0:fel_t_n$) = 0
integer(8), private :: t_acc(0:fel_t_n$) = 0
integer(8), private :: n_region(0:fel_t_n$) = 0
integer(8), private :: t_run0 = 0
real(rp), private :: t_thread(0:fel_t_n$) = 0
real(rp), private :: t_part(fel_tp_n$) = 0
integer(8), private :: t_span_open(fel_ts_n$) = 0
integer(8), private :: t_span(fel_ts_n$) = 0
real(rp), private :: t_wait = 0                ! Field solve: slowest thread less the mean, over the steps.
integer(8), private :: n_thread_step = 0       ! Steps handed to fel_timer_step_threads.
integer, private :: thread_file = 0            ! File of LUCIFER_THREAD_TIMES. 0: not looked for, 1: open, -1: none.
integer, private :: thread_unit = 0            ! Its unit while it is open. A unit of newunit is negative.
integer(8), private :: t_rate = 0

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_reset ()
!
! Routine to zero every phase and start the run clock.
! The driver calls this once before it reads its input. So the run total covers the
! whole process, and the work outside the walk is the difference.
!-

subroutine fel_timer_reset ()

t_open = 0
t_acc = 0
n_region = 0
t_thread = 0
t_part = 0
t_span_open = 0
t_span = 0
t_wait = 0
n_thread_step = 0
if (thread_file == 1) close (thread_unit)
thread_file = 0
call system_clock (t_run0, t_rate)

end subroutine fel_timer_reset

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_tic (iphase)
!
! Routine to open a phase.
!
! Note: Call this outside every parallel region. A phase must be closed by fel_toc on
! every path that reaches the footer.
!
! Input:
!   iphase -- integer: One of the fel_t_...$ phase indices.
!-

subroutine fel_tic (iphase)

integer iphase

call system_clock (t_open(iphase))

end subroutine fel_tic

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_toc (iphase)
!
! Routine to close a phase. The elapsed clock is added to the phase total and the region
! is counted.
!
! Input:
!   iphase -- integer: The phase fel_tic opened.
!-

subroutine fel_toc (iphase)

integer iphase
integer(8) now

call system_clock (now)
t_acc(iphase) = t_acc(iphase) + (now - t_open(iphase))
n_region(iphase) = n_region(iphase) + 1

end subroutine fel_toc

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_add_threads (iphase, secs)
!
! Routine to add to a phase the seconds that its threads spent in a loop over slices.
!
! Note: Call this outside the parallel loop, with the sum that the loop's reduction made.
!
! Input:
!   iphase -- integer: One of the fel_t_...$ phase indices.
!   secs   -- real(rp): The seconds of the loop, summed over its threads.
!-

subroutine fel_timer_add_threads (iphase, secs)

real(rp) secs
integer iphase

!

t_thread(iphase) = t_thread(iphase) + secs

end subroutine fel_timer_add_threads

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_thread_seconds (iphase) result (secs)
!
! Routine to give the seconds that the threads of a phase spent in its loops over
! slices, as fel_timer_add_threads accumulated them.
!
! Input:
!   iphase -- integer: One of the fel_t_...$ phase indices.
!
! Output:
!   secs   -- real(rp): The seconds summed over the threads, 0 for a phase with no such loop.
!-

function fel_timer_thread_seconds (iphase) result (secs)

real(rp) secs
integer iphase

!

secs = t_thread(iphase)

end function fel_timer_thread_seconds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_step_threads (secs, it_tail, n_work)
!
! Routine to take the seconds that each thread spent in the loops of the field solve of
! one step, and in two parts of them.
!
! The loop lasts as long as its slowest thread, so the largest of secs(1,:) less their
! mean over the n_work threads at work is the time that those threads waited in this
! step. It is added to the sum that fel_timer_wait_seconds returns.
!
! Where the environment variable LUCIFER_THREAD_TIMES names a file, the routine opens it
! at its first call and writes one line for each step: the count of the step, it_tail,
! then the microseconds of each thread in the loops, then those of each thread in the
! deposit, then those of each thread in the transforms, then those of each thread in the
! reductions for the stats record, separated by tabs. Lines that begin with # state the
! columns. A file that cannot be opened is passed over without a
! message, since the file serves a measurement and no result depends on it.
!
! Note: Call this outside the parallel loop.
!
! Input:
!   secs(:,0:) -- real(rp): The seconds of each thread in this step, by thread number:
!                   (1,:) in the loops, (2,:) of them in the deposit, (3,:) in the
!                   transforms and (4,:) in the reductions for the stats record.
!   it_tail    -- integer: The thread that took slice 1, the tail of the window, whose
!                   plane of the field record is the one that the slippage last zeroed.
!                   -1 if none.
!   n_work     -- integer: The threads at work in the loops (fel_loop_plan). The other
!                   threads of secs hold 0.
!-

subroutine fel_timer_step_threads (secs, it_tail, n_work)

real(rp) secs(:, 0:)
integer it_tail, n_work, ios, n_len, i, j
character(1000) path
character(1), parameter :: tab = achar(9)

!

if (size(secs, 2) == 0) return
t_wait = t_wait + (maxval(secs(1,:)) - sum(secs(1,:)) / max(1, min(n_work, size(secs, 2))))
n_thread_step = n_thread_step + 1

if (thread_file == 0) then
  thread_file = -1
  call get_environment_variable ('LUCIFER_THREAD_TIMES', path, length = n_len, status = ios)
  if (ios == 0 .and. n_len > 0 .and. path /= '') then
    open (newunit = thread_unit, file = trim(path), status = 'replace', action = 'write', iostat = ios)
    if (ios == 0) thread_file = 1
    if (thread_file == 1) then
      write (thread_unit, '(a)', iostat = ios) &
            '# The time of each thread in the loops of the field solve, one line for each step.'
      write (thread_unit, '(a)', iostat = ios) &
            '# Columns: the count of the step, the thread that took slice 1 (the tail of the window),'
      write (thread_unit, '(a)', iostat = ios) &
            '# then the microseconds of thread 0, 1, ... in the loops, then in the deposit,'
      write (thread_unit, '(a)', iostat = ios) &
            '# then in the transforms, then in the reductions for the stats record.'
      write (thread_unit, '(a)', iostat = ios) &
            '# A line that begins with #@ is an array in memory: the step, its name, its thread or -1,'
      write (thread_unit, '(a)', iostat = ios) &
            '# its address and its bytes. An array is written again at the step at which it moved.'
      write (thread_unit, '(a)', iostat = ios) &
            '# A line that begins with #= is a name and a text, such as the plan of the transform.'
      write (thread_unit, '(a, i0)', iostat = ios) '# threads: ', size(secs, 2)
      write (thread_unit, '(a, i0)', iostat = ios) '# threads at work: ', n_work
      write (thread_unit, '(a, i0)', iostat = ios) '# parts: ', size(secs, 1)
    endif
  endif
endif

if (thread_file == 1) then
  write (thread_unit, '(i0, a, i0, *(a, i0))', iostat = ios) n_thread_step, tab, it_tail, &
        ((tab, nint(1e6_rp * secs(j, i), 8), i = 0, ubound(secs, 2)), j = 1, size(secs, 1))
endif

end subroutine fel_timer_step_threads

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_thread_file_steps () result (n_step)
!
! Routine to give the number of steps written to the file of LUCIFER_THREAD_TIMES.
!
! Output:
!   n_step   -- integer(8): The steps that fel_timer_step_threads wrote, 0 where the
!                 file is not open.
!-

function fel_timer_thread_file_steps () result (n_step)

integer(8) n_step

!

n_step = 0
if (thread_file == 1) n_step = n_thread_step

end function fel_timer_thread_file_steps

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_thread_note (name, it, address, n_bytes)
!
! Routine to write to the file of LUCIFER_THREAD_TIMES where an array lies in memory.
! Nothing is done where the file is not open.
!
! The line begins with #@ and holds the count of the last step written, the name, the
! thread, the address and the bytes, separated by tabs. The file is flushed, so that a
! program which samples the run reads the line while the run goes on.
!
! Input:
!   name     -- character(*): The name of the array.
!   it       -- integer: The thread the array belongs to, -1 for an array of all threads.
!   address  -- integer(8): The address of its first element.
!   n_bytes  -- integer(8): Its size in bytes.
!-

subroutine fel_timer_thread_note (name, it, address, n_bytes)

character(*) name
integer it, ios
integer(8) address, n_bytes
character(1), parameter :: tab = achar(9)

!

if (thread_file /= 1) return
write (thread_unit, '(2a, i0, 3a, i0, a, i0, a, i0)', iostat = ios) &
      '#@', tab, n_thread_step, tab, trim(name), tab, it, tab, address, tab, n_bytes
flush (thread_unit, iostat = ios)

end subroutine fel_timer_thread_note

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_thread_text (name, text)
!
! Routine to write a name and a text to the file of LUCIFER_THREAD_TIMES, on a line that
! begins with #= and separates the two by a tab. Nothing is done where the file is not
! open.
!
! Input:
!   name     -- character(*): The name.
!   text     -- character(*): The text, on one line.
!-

subroutine fel_timer_thread_text (name, text)

character(*) name, text
integer ios
character(1), parameter :: tab = achar(9)

!

if (thread_file /= 1) return
write (thread_unit, '(5a)', iostat = ios) '#=', tab, trim(name), tab, trim(text)
flush (thread_unit, iostat = ios)

end subroutine fel_timer_thread_text

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_wait_seconds () result (secs)
!
! Routine to give the time that the loops of the field solve waited for their slowest
! thread: the seconds of the slowest thread less the mean of the threads, summed over the
! steps, as fel_timer_step_threads accumulated them.
!
! Output:
!   secs   -- real(rp): The seconds of the wait, 0 where no step was handed in.
!-

function fel_timer_wait_seconds () result (secs)

real(rp) secs

!

secs = t_wait

end function fel_timer_wait_seconds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_move (iphase_from, iphase_to, secs)
!
! Routine to take seconds from the total of one phase and give them to another.
!
! It serves a loop whose threads do the work of two phases: the loop is timed whole in
! the first, and the mean over the threads of what they did for the second is moved to
! it. The counts of the regions stay as they are.
!
! Input:
!   iphase_from -- integer: The phase the seconds were timed in, a fel_t_...$ index.
!   iphase_to   -- integer: The phase they belong to.
!   secs        -- real(rp): The seconds to move.
!-

subroutine fel_timer_move (iphase_from, iphase_to, secs)

real(rp) secs
integer iphase_from, iphase_to
integer(8) n_tick

!

n_tick = nint(secs * t_rate, 8)
t_acc(iphase_from) = t_acc(iphase_from) - n_tick
t_acc(iphase_to) = t_acc(iphase_to) + n_tick

end subroutine fel_timer_move

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_add_part (ipart, secs)
!
! Routine to add to a part of a phase the seconds that the threads spent in it.
!
! Note: Call this outside the parallel loop, with the sum that the loop's reduction made.
!
! Input:
!   ipart  -- integer: One of the fel_tp_...$ part indices.
!   secs   -- real(rp): The seconds of the part, summed over the threads.
!-

subroutine fel_timer_add_part (ipart, secs)

real(rp) secs
integer ipart

!

t_part(ipart) = t_part(ipart) + secs

end subroutine fel_timer_add_part

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_part_seconds (ipart) result (secs)
!
! Routine to give the seconds that the threads spent in a part of a phase, as
! fel_timer_add_part accumulated them.
!
! Input:
!   ipart  -- integer: One of the fel_tp_...$ part indices.
!
! Output:
!   secs   -- real(rp): The seconds summed over the threads.
!-

function fel_timer_part_seconds (ipart) result (secs)

real(rp) secs
integer ipart

!

secs = t_part(ipart)

end function fel_timer_part_seconds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_span_tic (ispan)
!
! Routine to open a span.
!
! Note: Call this outside every parallel region, as fel_tic is called.
!
! Input:
!   ispan  -- integer: One of the fel_ts_...$ span indices.
!-

subroutine fel_span_tic (ispan)

integer ispan

!

call system_clock (t_span_open(ispan))

end subroutine fel_span_tic

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_span_toc (ispan)
!
! Routine to close a span. The elapsed clock is added to the total of the span.
!
! Input:
!   ispan  -- integer: The span that fel_span_tic opened.
!-

subroutine fel_span_toc (ispan)

integer ispan
integer(8) now

!

call system_clock (now)
t_span(ispan) = t_span(ispan) + (now - t_span_open(ispan))

end subroutine fel_span_toc

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_span_add (ispan, secs)
!
! Routine to add a time measured elsewhere to a span. A negative time takes out of the
! span a part that another clock counts.
!
! Input:
!   ispan  -- integer: One of the fel_ts_...$ span indices.
!   secs   -- real(rp): The time to add [s].
!-

subroutine fel_span_add (ispan, secs)

integer ispan
real(rp) secs

!

t_span(ispan) = t_span(ispan) + nint(secs * t_rate, 8)

end subroutine fel_span_add

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_span_seconds (ispan) result (secs)
!
! Routine to give the accumulated seconds of one span.
!
! Input:
!   ispan  -- integer: One of the fel_ts_...$ span indices.
!
! Output:
!   secs   -- real(rp): The seconds accumulated in the span, 0 before the clock was started.
!-

function fel_span_seconds (ispan) result (secs)

real(rp) secs
integer ispan

!

secs = 0
if (t_rate > 0) secs = real(t_span(ispan), rp) / t_rate

end function fel_span_seconds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_seconds (iphase) result (secs)
!
! Routine to give one phase's accumulated seconds. fel_t_walk$ gives the walk.
!
! Input:
!   iphase -- integer: One of the fel_t_...$ phase indices.
!
! Output:
!   secs   -- real(rp): Seconds accumulated in that phase.
!-

function fel_timer_seconds (iphase) result (secs)

integer iphase
real(rp) secs

secs = 0
if (t_rate > 0) secs = real(t_acc(iphase), rp) / t_rate

end function fel_timer_seconds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_regions (iphase) result (n)
!
! Routine to return the number of times a phase was entered.
!
! Input:
!   iphase -- integer: The phase, one of the fel_t_ parameters.
!
! Output:
!   n      -- integer: The regions of the phase closed so far.
!-

function fel_timer_regions (iphase) result (n)

integer iphase, n

!

n = int(min(n_region(iphase), int(huge(1), 8)))

end function fel_timer_regions

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_timer_run_seconds () result (secs)
!
! Routine to give the seconds since fel_timer_reset, which the program calls before it
! reads anything, so the whole process.
!
! Output:
!   secs -- real(rp): The seconds, 0 before the clock was started.
!-

function fel_timer_run_seconds () result (secs)

real(rp) secs
integer(8) now

!

secs = 0
if (t_rate == 0) return
call system_clock (now)
secs = real(now - t_run0, rp) / t_rate

end function fel_timer_run_seconds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_timer_write (r_name)
!
! Routine to print the phase table.
! Each phase this run entered gets its region count, its seconds and its share of the
! walk. The unaccounted remainder, the walk and the run follow, and after them the spans
! that took time. Phases the run never entered are left out.
!
! The phases partition the walk, so the unaccounted row is the walk's own overhead: the
! element loop, the comb tests, the wake and space-charge setup per element, and the
! timers themselves. A large remainder means a phase is missing a timer.
!
! The "= FEL step" row is derived. It is the sum of the phases inside the step, which
! is the share the undulator segments own. It is left out of the leaf sum, so the leaf
! rows still add to the walk minus the remainder.
!
! Input:
!   r_name -- character(*): The caller's name, for out_io.
!-

subroutine fel_timer_write (r_name)

character(*) r_name
character(200) line
character(20) label
real(rp) walk, run, leaf_sum, frac, step
integer(8) now
integer ip

!

if (t_rate == 0) return

walk = fel_timer_seconds(fel_t_walk$)
call system_clock (now)
run = real(now - t_run0, rp) / t_rate

leaf_sum = 0
do ip = 1, fel_t_n$
  leaf_sum = leaf_sum + fel_timer_seconds(ip)
enddo

call out_io (s_blank$, r_name, ' Timing      phase                  regions      seconds     of walk')

! The step's own phases, then their subtotal, then everything outside the step. The
! subtotal follows the group because which phases a run enters depends on its mode.

do ip = fel_t_und_prep$, fel_t_unavg$
  call write_phase_row (ip)
enddo

step = 0
do ip = fel_t_und_prep$, fel_t_unavg$
  step = step + fel_timer_seconds(ip)
enddo
if (step > 0) then
  frac = 0
  if (walk > 0) frac = 100 * step / walk
  label = '= FEL step'
  write (line, '(a, a20, a13, f13.3, f11.1, a)') '             ', label, '', step, frac, '%'
  call out_io (s_blank$, r_name, trim(line))
endif

do ip = fel_t_slippage$, fel_t_n$
  call write_phase_row (ip)
enddo

frac = 0
if (walk > 0) frac = 100 * (walk - leaf_sum) / walk
label = 'unaccounted'
write (line, '(a, a20, a13, f13.3, f11.1, a)') '             ', label, '', &
      walk - leaf_sum, frac, '%'
call out_io (s_blank$, r_name, trim(line))

label = 'walk'
write (line, '(a, a20, i13, f13.3, f11.1, a)') '             ', label, &
      n_region(fel_t_walk$), walk, 100.0_rp, '%'
call out_io (s_blank$, r_name, trim(line))

! The run minus the walk is parsing, the beam and field build, the slippage schedule,
! and the final dumps and stats file.

label = 'run'
write (line, '(a, a20, a13, f13.3)') '             ', label, '', run
call out_io (s_blank$, r_name, trim(line))

! The spans that took time, under the names of their entries in the stats file. The
! first three are of the run outside the walk, and the others are parts of the slippage
! phase and of final_pulse.

do ip = 1, fel_ts_n$
  if (t_span(ip) == 0) cycle
  write (line, '(a, a20, a13, f13.3)') '             ', fel_span_name(ip), '', fel_span_seconds(ip)
  call out_io (s_blank$, r_name, trim(line))
enddo

!------------------------------------------------------------------------------
contains

!+
! Subroutine write_phase_row (iphase)
!
! Routine to print one phase row, or nothing when the run never entered the phase.
! For example, an averaged run prints no unaveraged step row.
!-

subroutine write_phase_row (iphase)

integer iphase
real(rp) f

if (n_region(iphase) == 0) return
f = 0
if (walk > 0) f = 100 * fel_timer_seconds(iphase) / walk
write (line, '(a, a20, i13, f13.3, f11.1, a)') '             ', fel_phase_name(iphase), &
      n_region(iphase), fel_timer_seconds(iphase), f, '%'
call out_io (s_blank$, r_name, trim(line))

end subroutine write_phase_row

end subroutine fel_timer_write

end module fel_timer_mod
