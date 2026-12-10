#!/bin/bash
#
# solve_form_table.sh times one step of the averaged field solve on the planes of a field
# record in five forms of its transforms (solve_form_probe.f90, compiled here): the form
# of the program, which copies a plane into a buffer of the thread, transforms it in
# place there and writes it back in a last pass, and forms whose transforms read or
# write the plane of the record itself. The probe holds no particles. It answers whether
# a transform that reads the record takes less time than the copy and the transform in
# the buffer, at several numbers of threads (docs/performance.md, perf-solve-form).
#
# The table gives, for each grid, number of threads and form, the median over the rounds
# of the wall time of the timed steps and of the time summed over the threads in the
# transforms and in everything else, and the sum of the two against that of the form of
# the program.
#
# Usage:
#   ./solve_form_table.sh [--threads "N1 N2 ..."] [--grids "256 384 512"] [--planes N]
#                         [--steps N] [--rounds N] [--plan patient|measure|estimate]
#                         [--work-dir <path>] [--python <path>]
#
# --threads defaults to 1 and the number of cores. --planes is the number of planes of
# the record at every number of threads, 96 by default, and 1024 is the window of
# node_field_table.sh. --steps is the timed steps of a form in a round, 20 by default.
# The plans are measured at FFTW_PATIENT by default, the level of the plans that the
# program takes from its wisdom, and the log of each run holds the plans. The first run of
# a grid measures its plans and writes them to a wisdom file in the work directory, which
# the runs of that grid at the other numbers of threads read, so that they have its plans.
#
# The compiler is FC, or gfortran. FFTW is taken from FFTW_ROOT, or from CONDA_PREFIX.
# Where OMP_PLACES and OMP_PROC_BIND are not set, the threads are bound to cores and
# spread, which on a node of two sockets puts the same number of threads on every
# last-level cache. The work directory is kept, with one log for each run.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THREADS=""
GRIDS="256 384 512"
PLANES=96
STEPS=20
ROUNDS=5
PLAN=patient
WORK_DIR=""
PYTHON="${PYTHON:-python3}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads)  THREADS="$2"; shift 2 ;;
    --grids)    GRIDS="$2"; shift 2 ;;
    --planes)   PLANES="$2"; shift 2 ;;
    --steps)    STEPS="$2"; shift 2 ;;
    --rounds)   ROUNDS="$2"; shift 2 ;;
    --plan)     PLAN="$2"; shift 2 ;;
    --work-dir) WORK_DIR="$2"; shift 2 ;;
    --python)   PYTHON="$2"; shift 2 ;;
    -h|--help)  sed -n '2,32p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

case "$PLAN" in
  patient|measure|estimate) ;;
  *) echo "--plan is patient, measure or estimate, not $PLAN" >&2; exit 2 ;;
esac

if [[ -z "$THREADS" ]]; then
  n_core="$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || true)"
  if [[ -z "$n_core" ]]; then n_core="$( (lscpu -p=core,socket 2>/dev/null || true) | grep -v '^#' | sort -u | wc -l | tr -d ' ')"; fi
  if [[ -z "$n_core" || "$n_core" == 0 ]]; then n_core="$(getconf _NPROCESSORS_ONLN)"; fi
  THREADS="1 $n_core"
fi

FC="${FC:-gfortran}"
FFTW_ROOT="${FFTW_ROOT:-${CONDA_PREFIX:-}}"
if [[ -z "$FFTW_ROOT" || ! -f "$FFTW_ROOT/include/fftw3.f03" ]]; then
  echo "No fftw3.f03 under FFTW_ROOT or CONDA_PREFIX: set FFTW_ROOT to the root of FFTW." >&2
  exit 2
fi

[[ -z "$WORK_DIR" ]] && WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/lucifer-solve-form-XXXXXX")"
mkdir -p "$WORK_DIR"
cd "$WORK_DIR"

# The linker that a conda compiler calls stands beside it.

fc_dir="$(dirname "$(command -v "$FC")")"
if ! PATH="$fc_dir:$PATH" "$FC" -O3 -ffp-contract=off -fopenmp -ffree-line-length-none -I"$FFTW_ROOT/include" \
       "$SCRIPT_DIR/solve_form_probe.f90" -o solve_form_probe -L"$FFTW_ROOT/lib" -lfftw3 \
       -Wl,-rpath,"$FFTW_ROOT/lib" > build.log 2>&1; then
  echo "The probe did not compile, see $WORK_DIR/build.log" >&2
  exit 1
fi

export OMP_PLACES="${OMP_PLACES:-cores}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-spread}"

{
  echo "date: $(date -u +%Y-%m-%dT%H:%MZ)"
  echo "host kind: $(uname -sm)"
  echo "compiler: $("$FC" --version | head -1)"
  echo "planes $PLANES steps $STEPS rounds $ROUNDS plan $PLAN places $OMP_PLACES bind $OMP_PROC_BIND"
  uptime
} > form.txt

: > form.tsv
for grid in $GRIDS; do
  for threads in $THREADS; do
    log="form_${grid}_${threads}.log"
    echo "  $grid points, $threads threads"
    wisdom=""
    [[ "$PLAN" != estimate ]] && wisdom="wisdom_${grid}_${PLAN}.txt"
    if ! OMP_NUM_THREADS="$threads" ./solve_form_probe "$grid" "$PLANES" "$STEPS" "$ROUNDS" "$PLAN" $wisdom > "$log" 2>&1; then
      echo "  the run failed, see $WORK_DIR/$log" >&2
      continue
    fi
    grep -E '^[0-9]+ [0-9]+ [0-9]+ [0-9]+ ' "$log" >> form.tsv || true
    grep -E '^# (points|the plans)' "$log" >> form.txt || true
  done
done
uptime >> form.txt

# The table of medians. The rows stay in form.tsv where no Python is found.

if ! command -v "$PYTHON" > /dev/null 2>&1; then
  echo "No Python at $PYTHON for the table: the rows are in $WORK_DIR/form.tsv." >&2
else
"$PYTHON" - form.tsv <<'EOF'
import collections, statistics, sys

rows = collections.OrderedDict()
for line in open(sys.argv[1]):
    v = line.split()
    rows.setdefault((int(v[0]), int(v[1]), v[4]), []).append([float(x) for x in v[5:8]])

print()
print(f"{'grid':>5s} {'threads':>7s} {'form':9s} {'wall':>9s} {'transforms':>11s} {'rest':>9s} {'sum':>9s} {'against in_place':>17s}")
base = {}
for (grid, threads, form), r in rows.items():
    wall = statistics.median(x[0] for x in r)
    fft = statistics.median(x[1] for x in r)
    rest = statistics.median(x[2] for x in r)
    total = statistics.median(x[1] + x[2] for x in r)
    if form == "in_place":
        base[grid, threads] = total
    ratio = total / base[grid, threads] if (grid, threads) in base else float("nan")
    print(f"{grid:5d} {threads:7d} {form:9s} {wall:9.3f} {fft:11.3f} {rest:9.3f} {total:9.3f} {ratio:17.3f}")
EOF
fi

wisdom_files="$(find . -maxdepth 1 -name 'wisdom_*.txt' | sort)"
tar -czf solve-form.tar.gz build.log form.txt form.tsv form_*.log $wisdom_files
echo
echo "The runs are in $WORK_DIR, packed as $WORK_DIR/solve-form.tar.gz"
