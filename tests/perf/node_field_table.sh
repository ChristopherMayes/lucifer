#!/bin/bash
#
# node_field_table.sh times the phases of a time-dependent run that pass over the
# radiation field, the field solve and the stats record, on a computer of many cores. It
# separates what can limit them there: the size of a field plane against the caches, the
# number of threads that share one last-level cache, the memory channels of a NUMA node,
# and the node that holds the memory against the node whose cores read it.
#
# The window is the one of run_perf_benchmark.sh --phases: slices of three wavelengths
# with 2048 particles each on the Aramis line (tests/bmad/aramis.bmad), 1024 slices by
# default. A run is one grid at one placement of the threads and one memory policy. The
# sets of runs:
#
#   grids    The window on each grid of --grids, with one, four and eight threads on
#            every last-level cache.
#   full     The whole line on the grid of --grid, with four and eight threads on every
#            last-level cache. The other sets stop at --track-end.
#   places   64 and 32 threads at placements that hold the NUMA nodes in use and change
#            the threads on a last-level cache, and on one socket.
#   memory   The memory interleaved over the nodes, and bound to the socket of the
#            threads and to the other socket (numactl). Also the C library's allocator
#            told to keep the memory that a thread frees, by its three environment
#            variables, which tests whether the buffers that FFTW allocates in each
#            transform are returned to the system and faulted in again.
#   profile  A sampling profile by symbol at one and at eight threads on every last-level
#            cache (perf record), and the nodes that hold the memory of a run (numastat).
#   probe    The rate at which the threads read and rewrite memory outside their caches
#            (node_memory_probe.c, compiled here), on memory of the thread's own node, of
#            the next node and of the other socket, at four placements.
#   scaling  For the comparison of two builds, and in no default run: the window on the
#            whole line at --grid and to --track-end at 512 points, and the two bunches
#            of the set gauss under the schedule that the program chooses, each at 16,
#            32, 64 and 128 threads. The script is run once for each build, with --exe
#            and a work directory of its own.
#   wait     For the time that the loops of the field solve wait for their slowest thread,
#            and in no default run: the window on the whole line at --grid with four
#            threads on every last-level cache, twice, and with eight, and to --track-end
#            at 512 points. Then the first of these runs again with the allocator of the
#            C library told to map every large array apart (MALLOC_MMAP_THRESHOLD_ at
#            its default, which stops glibc from raising it), told to keep what is freed
#            as in the set memory, with the memory bound to all nodes (numactl
#            --membind=all), which keeps the first-touch placement and takes the pages
#            out of the automatic NUMA balancing, and with no transparent huge pages.
#            Last a sampling profile of the same run by thread and symbol in cycles,
#            instructions and misses of the caches and of the address translation
#            (perf record).
#   owner    For the thread that plans the transverse transform first, whose allocator
#            holds the tables that FFTW shares among the plans of all threads, and in no
#            default run. The window on the whole line at --grid with the main thread
#            planning first, which is what the program does: four threads on every
#            last-level cache, twice, and eight, and to --track-end at 512 points. Then
#            a worker thread planning first (LUCIFER_FFT_FIRST_THREAD): thread 37 of 64
#            and thread 96 of 128 on the whole line, and thread 1 to --track-end at 4,
#            8, 16, 32, 64 and 128 threads, which gives the time of that thread's
#            transforms against the number of threads that read the tables. Last three
#            sampling profiles of the whole line at 64 threads by thread and symbol:
#            thread 37 planning first in the events of the set wait, and thread 37 and
#            the main thread planning first in cycles and in the fills of the first-level
#            data cache by their source, which are the events 0x43 of the AMD processors
#            of family 19h with the masks 0x02 (the third-level cache or another core
#            on it), 0x14 (the caches of other third-level caches) and 0x48 (memory).
#   record   For the thread that takes the reductions of a field plane for the stats
#            record, and in no default run. The window to --track-end on each grid of
#            --grids with two, four and eight threads on every last-level cache, each
#            with the stats record taking the reductions itself and with the thread
#            that has solved the plane taking them (LUCIFER_STATS_PLANE_BYTES at 0 and
#            at 1 GB), --rounds times, the order of the two exchanged from one round
#            to the next. A program that does not read the variable makes the same run
#            twice in a round, which gives the spread of its runs.
#   loops    For the loops over the field planes on fewer threads than the run has, and in
#            no default run. The window to --track-end on each grid of --grids: a run with
#            eight threads on every last-level cache in which the loops of the field
#            solve and of the stats record have every thread at work, then four, two and
#            one thread of every last-level cache (LUCIFER_PLANE_THREADS at a half, a
#            quarter and an eighth of the threads), against runs started with four, two
#            and one thread on every last-level cache. Then the first kind of run with a
#            quarter of the threads in the loops of the field solve and half of them in
#            that of the stats record, and with a quarter in both and the threads that
#            wait put to sleep at once (OMP_WAIT_POLICY=passive) and kept awake
#            (OMP_WAIT_POLICY=active). --rounds times, the order of the runs reversed
#            from one round to the next.
#   rule     For the number of threads that the program chooses for those loops in a
#            trial over its first steps, and in no default run. The window to --track-end
#            on each grid of --grids: with eight threads on every last-level cache as the
#            program runs it, and with every thread at work in the loops
#            (LUCIFER_PLANE_THREADS at the threads of the run), and with four, two and
#            one thread on every last-level cache as the program runs it. Where --exe-base
#            names the executable of the program before the change, its runs at the four
#            placements alternate with these. --rounds times, the order of the runs
#            reversed from one round to the next.
#   gauss    The Gaussian bunch and the uniform current of tests/perf/thread_balance/ at
#            --gauss-scale on every core, under the schedule that the program chooses and
#            under OMP_SCHEDULE=static, with the memory as first touched and interleaved.
#            The Gaussian bunch also under OMP_SCHEDULE=dynamic,8, in which a thread takes
#            eight adjacent slices where the program's dynamic schedule gives it one, so
#            that neighbouring elements of an array over the slices are mostly written by
#            one thread.
#
# A placement is three numbers, k cores on each last-level cache, m of those caches on
# each NUMA node and s sockets, written k<k>m<m>s<s>. The cores are read from /sys, and
# the threads are bound one to a core in that order (OMP_PLACES, OMP_PROC_BIND=close).
# Where /sys holds no topology the threads are not bound and their number is the product
# of --test-threads and nothing else, which serves to test the script on another computer.
#
# Each run appends one row to the table of --out: the wall time of the walk and of its
# phases, the time of the loops over slices summed over the threads, the parts of that
# time (the deposit and the transforms of the field solve, the passes of the stats record
# over the field planes and the planes whose passes the solving thread took), all from
# timing/ of the stats file. The row also holds the user
# and system time of the process, its page faults and its largest resident memory, and
# where perf counts for this user the cycles, instructions and cache misses of the run in
# user mode (perf stat). Every run also leaves five files for the threads: the time of
# each thread in the loops of the field solve for every step, in the deposit, in the
# transforms and in the reductions for the stats record, the addresses of the arrays of
# the solve and of the working buffer of a
# transform, and the plan of the transform, which lucifer writes under
# LUCIFER_THREAD_TIMES, with what node_field_row.py --thread-times reads from it; what /proc
# states for each thread of the program every five seconds, its processor, its user and
# system time, its faults and its counts of the automatic NUMA balancing; the NUMA node
# of the pages of those arrays and the mappings of the program every 2.5 seconds; and the
# change of the counters of /proc/vmstat for that balancing over the run. The files that a run
# writes as its result are removed after its row is written. A run that fails is named
# at the end and the others are still made. The script ends by packing the table, the
# logs and the notes into node-field.tar.gz.
#
# Usage:
#   ./node_field_table.sh [--exe <path>] [--exe-base <path>] [--python <path>] [--work-dir <path>]
#                         [--out <file>]
#                         [--sets "grids places memory probe profile gauss full"]
#                         [--grids "128 256 512"] [--grid 256] [--slices 1024]
#                         [--track-end "UND##3"] [--gauss-scale 4] [--rounds 2]
#                         [--test-threads N]
#
# The plans of the transverse transform are measured first (lucifer --fft-wisdom) for the
# grids that the wisdom file of the computer lacks. The work directory is kept.
set -u
set -o pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../util/locations.sh
source "$SCRIPT_DIR/../../util/locations.sh"
EXE=""; EXE_BASE=""; PYTHON=""; WORK_DIR=""; OUT=""; SETS="grids places memory probe profile gauss full"
GRIDS="128 256 512"; GRID=256; SLICES=1024; TRACK_END="UND##3"; GAUSS_SCALE=4; ROUNDS=2; TEST_THREADS=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --exe)          EXE="$2";          shift 2 ;;
    --exe-base)     EXE_BASE="$2";     shift 2 ;;
    --python)       PYTHON="$2";       shift 2 ;;
    --work-dir)     WORK_DIR="$2";     shift 2 ;;
    --out)          OUT="$2";          shift 2 ;;
    --sets)         SETS="$2";         shift 2 ;;
    --grids)        GRIDS="$2";        shift 2 ;;
    --grid)         GRID="$2";         shift 2 ;;
    --slices)       SLICES="$2";       shift 2 ;;
    --track-end)    TRACK_END="$2";    shift 2 ;;
    --gauss-scale)  GAUSS_SCALE="$2";  shift 2 ;;
    --rounds)       ROUNDS="$2";       shift 2 ;;
    --test-threads) TEST_THREADS="$2"; shift 2 ;;
    -h|--help)      sed -n '2,135p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done
if [[ -z "$EXE" ]]; then
  for candidate in "$PRODUCTION_BIN/lucifer" "$DEBUG_BIN/lucifer"; do
    [[ -x "$candidate" ]] && { EXE="$candidate"; break; }
  done
fi
if [[ -z "$EXE" || ! -x "$EXE" ]]; then
  echo "Error: no lucifer binary found (use --exe)." >&2; exit 1
fi
[[ "$EXE" == /* ]] || EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")"
if [[ -n "$EXE_BASE" ]]; then
  [[ -x "$EXE_BASE" ]] || { echo "Error: --exe-base names no executable: $EXE_BASE" >&2; exit 1; }
  [[ "$EXE_BASE" == /* ]] || EXE_BASE="$(cd "$(dirname "$EXE_BASE")" && pwd)/$(basename "$EXE_BASE")"
fi
if [[ -z "$PYTHON" ]]; then
  for candidate in "${LUCIFER_PYTHON:-}" "${CONDA_PREFIX:-}/bin/python3" \
                   "$(conda info --base 2>/dev/null)/envs/bmad-fel-validate/bin/python3" \
                   "$(command -v python3 2>/dev/null)"; do
    if [[ -n "$candidate" && -x "$candidate" ]]; then PYTHON="$candidate"; break; fi
  done
fi
if [[ -z "$PYTHON" || ! -x "$PYTHON" ]] || ! "$PYTHON" -c "import h5py" 2>/dev/null; then
  echo "Error: no python3 with h5py found (use --python)." >&2; exit 1
fi
if [[ -z "$WORK_DIR" ]]; then
  WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/lucifer-node-field.XXXXXX")"
fi
mkdir -p "$WORK_DIR" || exit 1
WORK_DIR="$(cd "$WORK_DIR" && pwd)"
[[ -n "$OUT" ]] || OUT="$WORK_DIR/node-field.tsv"
[[ "$OUT" == /* ]] || OUT="$PWD/$OUT"
TOPOLOGY="$SCRIPT_DIR/node_topology.py"
ROW="$SCRIPT_DIR/node_field_row.py"
PERF="$(command -v perf 2>/dev/null || true)"
# perf is used only where it counts for this user.
if [[ -n "$PERF" ]] && ! "$PERF" stat -e cycles:u -o /dev/null -- true > /dev/null 2>&1; then PERF=""; fi
FAILED=""
NUMACTL="$(command -v numactl 2>/dev/null || true)"
cd "$WORK_DIR" || exit 1
cp "$LUCIFER_DIR/tests/bmad/aramis.bmad" "$LUCIFER_DIR/examples/lcls/lcls.bmad" "$SCRIPT_DIR"/thread_balance/* . || exit 1
unset OMP_SCHEDULE OMP_PLACES OMP_PROC_BIND OMP_NUM_THREADS

# The window of run_perf_benchmark.sh --phases at the number of slices of this run.
awk -v n="$SLICES" 'BEGIN {
  printf "lattice = \"aramis.bmad\"\n\n[run]\nout_root = \"window\"\n\n"
  printf "[window]\nwindow_length = %.6e\nn_wavelength = 3\n\n", n * 3e-10
  printf "[beam]\nn_particle = 2048\nbunch_charge = 2.881993782512e-13\nz_distribution = \"GRID\"\n"
  printf "z_min = -%.6e\nz_max = %.6e\nsig_pz = 8.804506566858e-5\n", n * 1.5e-10, n * 1.5e-10
  printf "a_norm_emit = 4e-7\nb_norm_emit = 4e-7\nshot_noise = true\n\n"
  printf "[field]\nlambda0 = 1e-10\nseed_power = 0\ngrid_n_pts = 256\ngrid_half_width = 2e-4\n"
}' > window.toml

# The computer, the build and the tools, for the record of the table.
{
  echo "date: $(date -u +%Y-%m-%dT%H:%MZ)"
  echo "host kind: $(uname -sm)"
  "$EXE" --version
  [[ -n "$EXE_BASE" ]] && { echo "the executable of --exe-base:"; "$EXE_BASE" --version; }
  echo "perf: ${PERF:-none}    numactl: ${NUMACTL:-none}"
  [[ -r /proc/sys/kernel/numa_balancing ]] && echo "numa_balancing: $(cat /proc/sys/kernel/numa_balancing)"
  command -v lscpu > /dev/null && lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Core|Socket|NUMA node\(s\)|L1d|L2|L3'
  "$PYTHON" "$TOPOLOGY" --summary
  [[ -n "$NUMACTL" ]] && "$NUMACTL" -H
} > node.txt 2>&1

# The plans of the grids, measured once on this computer.
wisdom_grids="$(printf '%s\n' $GRIDS $GRID 128 512 | sort -n -u | tr '\n' ' ')"
# shellcheck disable=SC2086
"$EXE" --fft-wisdom $wisdom_grids > fft_wisdom.txt 2>&1 || { echo "Error: the wisdom run failed, see $WORK_DIR/fft_wisdom.txt" >&2; exit 1; }

echo "lucifer: $EXE"
echo "work directory: $WORK_DIR    table: $OUT    sets: $SETS"

# run_one <set> <tag> <input> <placement> <memory> <schedule> [<key=value> ...] makes one
# run and appends its row. The placement is k<k>m<m>s<s>. The memory policy is first
# (pages lie where they are first written), interleave, local (bound to the sockets of
# the threads), remote (bound to the other sockets), malloc (first, with the allocator
# keeping what is freed), mmap (first, with the allocator mapping every array of 128 kB
# or more apart), nobalance (bound to all nodes, which is first with the pages left out
# of the automatic NUMA balancing) or nohuge (first, with no transparent huge pages). The
# schedule is program, or a value of OMP_SCHEDULE. Where FIRST_THREAD is set, that thread
# plans the transverse transform first (LUCIFER_FFT_FIRST_THREAD). Where STATS_BYTES is
# set, it is the largest plane whose reductions for the stats record the solving thread
# takes (LUCIFER_STATS_PLANE_BYTES). Where PLANE_THREADS is set, it is the threads at work
# in the loops of the field solve and of the stats record (LUCIFER_PLANE_THREADS). Where
# WAIT_POLICY is set, it is the OMP_WAIT_POLICY of the run. Where RUN_EXE is set, it is the
# executable of the run in place of that of --exe.
run_one () {
  local set="$1" tag="$2" input="$3" place="$4" memory="$5" schedule="$6"; shift 6
  local spec threads places nodes policy="$memory" cmd=() pre=() sample=()
  [[ "$memory" == malloc || "$memory" == mmap || "$memory" == nobalance || "$memory" == nohuge ]] && policy=first
  [[ "$memory" == nohuge ]] && sample=(--no-huge-pages)
  spec="$("$PYTHON" "$TOPOLOGY" --place "$place" --memory "$policy" ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" \
    || { echo "  $tag FAILED: no placement $place on this computer"; FAILED="$FAILED $tag"; return 0; }
  threads="$(sed -n 1p <<< "$spec")"; places="$(sed -n 2p <<< "$spec")"; nodes="$(sed -n 3p <<< "$spec")"
  cmd=(env "OMP_NUM_THREADS=$threads" "LUCIFER_THREAD_TIMES=$tag.threads.tsv")
  [[ -n "$places" ]] && cmd+=("OMP_PLACES=$places" "OMP_PROC_BIND=close")
  [[ "$schedule" != program ]] && cmd+=("OMP_SCHEDULE=$schedule")
  [[ -n "${FIRST_THREAD:-}" ]] && cmd+=("LUCIFER_FFT_FIRST_THREAD=$FIRST_THREAD")
  [[ -n "${STATS_BYTES:-}" ]] && cmd+=("LUCIFER_STATS_PLANE_BYTES=$STATS_BYTES")
  [[ -n "${PLANE_THREADS:-}" ]] && cmd+=("LUCIFER_PLANE_THREADS=$PLANE_THREADS")
  [[ -n "${WAIT_POLICY:-}" ]] && cmd+=("OMP_WAIT_POLICY=$WAIT_POLICY")
  if [[ "$memory" == malloc ]]; then
    # glibc reads these three at the start of the process. 32 MB is the largest threshold it accepts.
    cmd+=("MALLOC_MMAP_THRESHOLD_=33554432" "MALLOC_TRIM_THRESHOLD_=4294967296" "MALLOC_TOP_PAD_=67108864")
  elif [[ "$memory" == mmap ]]; then
    # The default value. Setting it stops glibc from raising the threshold to the size of an array that was freed.
    cmd+=("MALLOC_MMAP_THRESHOLD_=131072")
  elif [[ "$memory" != first && "$memory" != nohuge ]]; then
    if [[ -z "$NUMACTL" || -z "$places" ]]; then echo "  $tag skipped: no numactl or no topology"; return 0; fi
    case "$memory" in
      interleave) pre=("$NUMACTL" "--interleave=all") ;;
      nobalance)  pre=("$NUMACTL" "--membind=all") ;;
      *)          pre=("$NUMACTL" "--membind=$nodes") ;;
    esac
  fi
  [[ -n "$PERF" ]] && pre+=("$PERF" stat -x , -o "$tag.perf" -e task-clock:u,cycles:u,instructions:u,cache-references:u,cache-misses:u --)
  if ! "${cmd[@]}" "$PYTHON" "$ROW" --rusage "$tag.rusage" --tasks "$tag.tasks.tsv" --vmstat "$tag.vmstat.txt" \
        --pages "$tag.pages.tsv" --maps "$tag.maps.tsv" ${sample[@]+"${sample[@]}"} -- \
        ${pre[@]+"${pre[@]}"} "${RUN_EXE:-$EXE}" "$input" run.out_root="$tag" "$@" > "$tag.log" 2>&1; then
    echo "  $tag FAILED, see $WORK_DIR/$tag.log"; FAILED="$FAILED $tag"; return 0
  fi
  "$PYTHON" "$ROW" --out "$OUT" --set "$set" --tag "$tag" --place "$place" --threads "$threads" --memory "$memory" \
      --schedule "$schedule" || FAILED="$FAILED $tag"
  if [[ -s "$tag.threads.tsv" ]]; then
    "$PYTHON" "$ROW" --thread-times "$tag.threads.tsv" --place "$place" --places "$places" --tasks "$tag.tasks.tsv" \
        --pages "$tag.pages.tsv" > "$tag.threads.txt" 2>&1
  fi
  rm -f -- "$tag.stats.h5" "$tag-final.beam.h5" "$tag-final.wf.h5" "$tag-pulse.wf.h5" "$tag.resolved.toml" "$tag.perf" \
      "$tag.rusage"
}

# profile_events prints the events of a profile by thread: the cycles, the instructions and
# the misses of the caches, with the misses of the first-level cache and of the address
# translation where perf knows them. fill_events prints the cycles and the fills of the
# first-level data cache by their source, each raw event where perf accepts it.
profile_events () {
  local events="cycles:u,instructions:u,cache-misses:u"
  local more="$events,L1-dcache-load-misses:u,dTLB-load-misses:u"
  "$PERF" stat -e "$more" -o /dev/null -- true > /dev/null 2>&1 && events="$more"
  echo "$events"
}
fill_events () {
  local events="cycles:u" raw
  for raw in r0243:u r1443:u r4843:u; do
    "$PERF" stat -e "$raw" -o /dev/null -- true > /dev/null 2>&1 && events="$events,$raw"
  done
  echo "$events"
}

# profile_threads <tag> <placement> <events> [<key=value> ...] samples one run of the window
# at --grid by thread and symbol in the events given (perf record) and leaves the sums as
# text. Nothing is done where perf does not count for this user. FIRST_THREAD is as in run_one.
profile_threads () {
  [[ -n "$PERF" ]] || return 0
  local tag="$1" place="$2" events="$3"; shift 3
  local spec places
  spec="$("$PYTHON" "$TOPOLOGY" --place "$place" --memory first ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" \
    || { echo "  $tag FAILED: no placement $place on this computer"; FAILED="$FAILED $tag"; return 0; }
  places="$(sed -n 2p <<< "$spec")"
  if env OMP_NUM_THREADS="$(sed -n 1p <<< "$spec")" ${places:+"OMP_PLACES=$places"} ${places:+"OMP_PROC_BIND=close"} \
      ${FIRST_THREAD:+"LUCIFER_FFT_FIRST_THREAD=$FIRST_THREAD"} LUCIFER_THREAD_TIMES="$tag.threads.tsv" \
      "$PYTHON" "$ROW" --rusage "$tag.rusage" --tasks "$tag.tasks.tsv" --vmstat "$tag.vmstat.txt" \
      --pages "$tag.pages.tsv" --maps "$tag.maps.tsv" -- \
      "$PERF" record -F 99 -e "$events" -o "$tag.data" -- \
      "$EXE" window.toml run.out_root="$tag" field.grid_n_pts="$GRID" "$@" > "$tag.log" 2>&1; then
    # A thread is the key pid of perf report. perf script gives the same sums where that key is not known.
    "$PERF" report -i "$tag.data" --stdio --sort pid,symbol 2> "$tag.report.log" | grep -v '^$' \
        | awk '/^#/ || $1 + 0 >= 0.02' > "$tag.by_thread_symbol.txt"
    "$PERF" report -i "$tag.data" --stdio --sort pid 2>> "$tag.report.log" | grep -v '^$' > "$tag.by_thread.txt"
    "$PERF" script -i "$tag.data" -F tid,period,event,ip,sym 2> "$tag.script.log" | awk '
        { for (i = 2; i <= NF; i++) if ($i ~ /:$/) {
            name = ""; for (j = i + 2; j <= NF; j++) name = name (j > i + 2 ? " " : "") $j
            sum[$1 "\t" $i "\t" name] += $(i - 1); break } }
        END { for (key in sum) print key "\t" sum[key] }' | sort > "$tag.by_thread_symbol.tsv"
    "$PYTHON" "$ROW" --thread-times "$tag.threads.tsv" --place "$place" --places "$places" --tasks "$tag.tasks.tsv" \
        --pages "$tag.pages.tsv" > "$tag.threads.txt" 2>&1
    echo "  $tag done"
  else
    echo "  $tag: perf record failed, see $WORK_DIR/$tag.log"
  fi
  rm -f -- "$tag.data" "$tag.stats.h5" "$tag-final.beam.h5" "$tag-final.wf.h5" "$tag-pulse.wf.h5" "$tag.resolved.toml" \
      "$tag.rusage"
}

# window <set> <tag> <grid> <placement> <memory> [<key=value> ...] runs the window on one grid.
window () {
  local set="$1" tag="$2" grid="$3" place="$4" memory="$5"; shift 5
  run_one "$set" "$tag" window.toml "$place" "$memory" program field.grid_n_pts="$grid" "$@"
}

# The keys that thread_balance_table.sh --scale sets, at the lengths and the charge of its input files.
n_slice=$((300 * GAUSS_SCALE))
charge="$(awk -v k="$GAUSS_SCALE" 'BEGIN {printf "%.6e", 1.704e-12 * k}')"
sig_z="$(awk -v k="$GAUSS_SCALE" 'BEGIN {printf "%.6e", 6.795e-8 * k}')"
z_half="$(awk -v k="$GAUSS_SCALE" 'BEGIN {printf "%.6e", 2.71786e-7 * k}')"

for set in $SETS; do
  case "$set" in
    grids)
      for grid in $GRIDS; do
        for place in k1m2s2 k4m2s2 k8m2s2; do
          window grids "grids_${grid}_${place}" "$grid" "$place" first run.track_end="$TRACK_END"
        done
      done ;;
    full)
      for place in k4m2s2 k8m2s2; do
        window full "full_${GRID}_${place}" "$GRID" "$place" first
      done ;;
    scaling)
      for place in k1m2s2 k2m2s2 k4m2s2 k8m2s2; do
        window scaling "scaling_${GRID}_${place}" "$GRID" "$place" first
        window scaling "scaling_512_${place}" 512 "$place" first run.track_end="$TRACK_END"
        run_one scaling "scaling_gauss_${place}" gauss.toml "$place" first program \
            window.n_slice="$n_slice" beam.bunch_charge="$charge" beam.sig_z="$sig_z"
        run_one scaling "scaling_flat_${place}" flat.toml "$place" first program \
            window.n_slice="$n_slice" beam.bunch_charge="$charge" beam.z_min="-$z_half" beam.z_max="$z_half"
      done ;;
    wait)
      window wait "wait_${GRID}_k4m2s2" "$GRID" k4m2s2 first
      window wait "wait_${GRID}_k4m2s2_again" "$GRID" k4m2s2 first
      window wait "wait_${GRID}_k8m2s2" "$GRID" k8m2s2 first
      window wait "wait_512_k4m2s2" 512 k4m2s2 first run.track_end="$TRACK_END"
      for memory in mmap malloc nobalance nohuge; do
        window wait "wait_${GRID}_k4m2s2_${memory}" "$GRID" k4m2s2 "$memory"
      done
      profile_threads "wait_profile_${GRID}_k4m2s2" k4m2s2 "$(profile_events)" ;;
    owner)
      window owner "owner_${GRID}_k4m2s2_main" "$GRID" k4m2s2 first
      window owner "owner_${GRID}_k4m2s2_main_again" "$GRID" k4m2s2 first
      window owner "owner_${GRID}_k8m2s2_main" "$GRID" k8m2s2 first
      window owner "owner_512_k4m2s2_main" 512 k4m2s2 first run.track_end="$TRACK_END"
      FIRST_THREAD=37 window owner "owner_${GRID}_k4m2s2_t37" "$GRID" k4m2s2 first
      FIRST_THREAD=96 window owner "owner_${GRID}_k8m2s2_t96" "$GRID" k8m2s2 first
      for place in k1m1s1 k1m2s1 k1m2s2 k2m2s2 k4m2s2 k8m2s2; do
        FIRST_THREAD=1 window owner "owner_${GRID}_${place}_t1" "$GRID" "$place" first run.track_end="$TRACK_END"
      done
      FIRST_THREAD=37 profile_threads "owner_profile_${GRID}_k4m2s2_t37" k4m2s2 "$(profile_events)"
      FIRST_THREAD=37 profile_threads "owner_fills_${GRID}_k4m2s2_t37" k4m2s2 "$(fill_events)"
      profile_threads "owner_fills_${GRID}_k4m2s2_main" k4m2s2 "$(fill_events)" ;;
    record)
      for ((round = 1; round <= ROUNDS; round++)); do
        orders="record solve"; (( round % 2 == 0 )) && orders="solve record"
        for grid in $GRIDS; do
          for place in k2m2s2 k4m2s2 k8m2s2; do
            for order in $orders; do
              bytes=0; [[ "$order" == solve ]] && bytes=1000000000
              STATS_BYTES="$bytes" window record "record_${grid}_${place}_${order}_${round}" "$grid" "$place" first \
                  run.track_end="$TRACK_END"
            done
          done
        done
      done ;;
    loops)
      # The threads of the run with eight on every last-level cache, for the three smaller numbers.
      spec="$("$PYTHON" "$TOPOLOGY" --place k8m2s2 --memory first ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" || exit 1
      all="$(sed -n 1p <<< "$spec")"
      for ((round = 1; round <= ROUNDS; round++)); do
        cases="in:1 in:2 in:4 in:8 run:k4m2s2 run:k2m2s2 run:k1m2s2 two:4 passive:4 active:4"
        (( round % 2 == 0 )) && cases="active:4 passive:4 two:4 run:k1m2s2 run:k2m2s2 run:k4m2s2 in:8 in:4 in:2 in:1"
        for grid in $GRIDS; do
          for c in $cases; do
            kind="${c%%:*}"; arg="${c##*:}"
            case "$kind" in
              in)
                tag="loops_${grid}_k8m2s2_p$((all / arg))_${round}"
                if (( arg == 1 )); then
                  window loops "$tag" "$grid" k8m2s2 first run.track_end="$TRACK_END"
                else
                  PLANE_THREADS="$((all / arg))" window loops "$tag" "$grid" k8m2s2 first run.track_end="$TRACK_END"
                fi ;;
              run)
                window loops "loops_${grid}_${arg}_${round}" "$grid" "$arg" first run.track_end="$TRACK_END" ;;
              two)
                PLANE_THREADS="$((all / arg)),$((2 * all / arg))" window loops \
                    "loops_${grid}_k8m2s2_p$((all / arg))s$((2 * all / arg))_${round}" "$grid" k8m2s2 first \
                    run.track_end="$TRACK_END" ;;
              passive|active)
                PLANE_THREADS="$((all / arg))" WAIT_POLICY="$kind" window loops \
                    "loops_${grid}_k8m2s2_p$((all / arg))_${kind}_${round}" "$grid" k8m2s2 first \
                    run.track_end="$TRACK_END" ;;
            esac
          done
        done
      done ;;
    rule)
      spec="$("$PYTHON" "$TOPOLOGY" --place k8m2s2 --memory first ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" || exit 1
      all="$(sed -n 1p <<< "$spec")"
      for ((round = 1; round <= ROUNDS; round++)); do
        cases="base:k8m2s2 rule:k8m2s2 all:k8m2s2 base:k4m2s2 rule:k4m2s2 base:k2m2s2 rule:k2m2s2 base:k1m2s2 rule:k1m2s2"
        (( round % 2 == 0 )) && cases="rule:k1m2s2 base:k1m2s2 rule:k2m2s2 base:k2m2s2 rule:k4m2s2 base:k4m2s2 all:k8m2s2 rule:k8m2s2 base:k8m2s2"
        for grid in $GRIDS; do
          for c in $cases; do
            kind="${c%%:*}"; place="${c##*:}"
            tag="rule_${grid}_${place}_${kind}_${round}"
            case "$kind" in
              base)
                if [[ -n "$EXE_BASE" ]]; then
                  RUN_EXE="$EXE_BASE" window rule "$tag" "$grid" "$place" first run.track_end="$TRACK_END"
                fi ;;
              rule)
                window rule "$tag" "$grid" "$place" first run.track_end="$TRACK_END" ;;
              all)
                PLANE_THREADS="$all" window rule "$tag" "$grid" "$place" first run.track_end="$TRACK_END" ;;
            esac
          done
        done
      done ;;
    places)
      for place in k8m1s2 k8m2s1 k2m2s2 k4m1s2 k4m2s1 k8m1s1; do
        window places "places_${GRID}_${place}" "$GRID" "$place" first run.track_end="$TRACK_END"
      done ;;
    memory)
      window memory "memory_${GRID}_k8m2s2_interleave" "$GRID" k8m2s2 interleave run.track_end="$TRACK_END"
      for memory in local remote interleave; do
        window memory "memory_${GRID}_k8m2s1_${memory}" "$GRID" k8m2s1 "$memory" run.track_end="$TRACK_END"
      done
      for place in k1m2s2 k4m2s2 k8m2s2; do
        window memory "memory_${GRID}_${place}_malloc" "$GRID" "$place" malloc run.track_end="$TRACK_END"
      done ;;
    profile)
      # The memory of a run by node, read while the run is in its walk.
      if command -v numastat > /dev/null; then
        spec="$("$PYTHON" "$TOPOLOGY" --place k8m2s2 --memory first ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" || exit 1
        places="$(sed -n 2p <<< "$spec")"
        env OMP_NUM_THREADS="$(sed -n 1p <<< "$spec")" ${places:+"OMP_PLACES=$places"} ${places:+"OMP_PROC_BIND=close"} \
            "$EXE" window.toml run.out_root=numastat field.grid_n_pts="$GRID" run.track_end="$TRACK_END" > numastat.log 2>&1 &
        pid=$!
        for wait_s in 4 4 4 4 4 4; do
          /bin/sleep "$wait_s"
          kill -0 "$pid" 2> /dev/null && numastat -p "$pid" >> numastat.txt 2>&1
        done
        wait "$pid"
        rm -f -- numastat.stats.h5 numastat-final.beam.h5 numastat-final.wf.h5 numastat-pulse.wf.h5 numastat.resolved.toml
      fi
      # The cycles of a run by symbol, at one and at eight threads on every last-level cache.
      if [[ -n "$PERF" ]]; then
        for place in k1m2s2 k8m2s2; do
          spec="$("$PYTHON" "$TOPOLOGY" --place "$place" --memory first ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" || exit 1
          places="$(sed -n 2p <<< "$spec")"
          tag="profile_${GRID}_${place}"
          env OMP_NUM_THREADS="$(sed -n 1p <<< "$spec")" ${places:+"OMP_PLACES=$places"} ${places:+"OMP_PROC_BIND=close"} \
              "$PERF" record -F 99 -e cycles:u -o "$tag.data" -- \
              "$EXE" window.toml run.out_root="$tag" field.grid_n_pts="$GRID" run.track_end="$TRACK_END" > "$tag.log" 2>&1 \
            || { echo "  $tag: perf record failed, see $WORK_DIR/$tag.log"; continue; }
          "$PERF" report -i "$tag.data" --stdio --sort dso,symbol 2> /dev/null | grep -v '^$' | head -70 > "$tag.symbols.txt"
          rm -f -- "$tag.data" "$tag.stats.h5" "$tag-final.beam.h5" "$tag-final.wf.h5" "$tag-pulse.wf.h5" "$tag.resolved.toml"
          echo "  $tag done"
        done
      fi ;;
    probe)
      cc="${CC:-$(command -v cc 2>/dev/null || true)}"
      if [[ -z "$cc" ]] || ! "$cc" -O3 -fopenmp -o node_memory_probe "$SCRIPT_DIR/node_memory_probe.c" > probe_build.log 2>&1; then
        echo "  probe skipped: no C compiler with OpenMP (set CC), see $WORK_DIR/probe_build.log"
      else
        : > probe.txt
        for place in k1m2s2 k4m2s2 k8m2s2 k8m2s1; do
          spec="$("$PYTHON" "$TOPOLOGY" --place "$place" --memory first ${TEST_THREADS:+--test-threads "$TEST_THREADS"})" || exit 1
          threads="$(sed -n 1p <<< "$spec")"; places="$(sed -n 2p <<< "$spec")"
          # The threads of one node are k times m, and half the threads of two sockets are one socket.
          [[ "$place" =~ ^k([0-9]+)m([0-9]+)s([0-9]+)$ ]] || exit 1
          shifts="0 $((BASH_REMATCH[1] * BASH_REMATCH[2]))"
          [[ "${BASH_REMATCH[3]}" -gt 1 ]] && shifts="$shifts $((threads / 2))"
          for shift in $shifts; do
            printf '%s ' "$place" >> probe.txt
            env OMP_NUM_THREADS="$threads" ${places:+"OMP_PLACES=$places"} ${places:+"OMP_PROC_BIND=close"} \
                ./node_memory_probe $((16 * GRID * GRID)) 64 "$shift" 20 >> probe.txt 2>&1
          done
        done
        cat probe.txt
      fi ;;
    gauss)
      for memory in first interleave; do
        for schedule in program static; do
          run_one gauss "gauss_${memory}_${schedule}" gauss.toml k8m2s2 "$memory" "$schedule" \
              window.n_slice="$n_slice" beam.bunch_charge="$charge" beam.sig_z="$sig_z"
        done
        run_one gauss "flat_${memory}_program" flat.toml k8m2s2 "$memory" program \
            window.n_slice="$n_slice" beam.bunch_charge="$charge" beam.z_min="-$z_half" beam.z_max="$z_half"
      done
      run_one gauss gauss_first_dynamic8 gauss.toml k8m2s2 first dynamic,8 \
          window.n_slice="$n_slice" beam.bunch_charge="$charge" beam.sig_z="$sig_z" ;;
    *) echo "Unknown set: $set" >&2; exit 2 ;;
  esac
done

if [[ -f "$OUT" ]]; then
  echo
  "$PYTHON" "$ROW" --print "$OUT"
  [[ "$OUT" == "$WORK_DIR"/* ]] || cp "$OUT" "$WORK_DIR/"
fi
find . -maxdepth 1 -type f \( -name '*.log' -o -name '*.txt' -o -name '*.tsv' \) -print0 \
  | tar -czf node-field.tar.gz --null -T - || echo "the archive was not written" >&2
echo
if [[ -n "$FAILED" ]]; then echo "Runs that failed:$FAILED"; fi
echo "Send back: $WORK_DIR/node-field.tar.gz"
[[ -z "$FAILED" ]]
