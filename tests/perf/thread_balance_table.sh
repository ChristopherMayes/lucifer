#!/bin/bash
#
# thread_balance_table.sh times a run whose slices hold unequal numbers of particles
# against one whose slices hold equal numbers, at several numbers of threads. The two
# input files of thread_balance/ load the same electrons into the same slices on four
# undulator segments of the LCLS line: gauss.toml as a Gaussian bunch in a window of eight
# rms lengths, and flat.toml at a uniform current. A phase whose loop over slices gives
# every thread the same number of particles takes the same time in both.
#
# The table gives, for each input file and number of threads, the schedule of the loops
# over slices, the wall time of the walk and of its phases from the stats file of the
# fastest round, and the threads that the loop of the particle push kept at work:
# timing/particle_push_threads over timing/particle_push (docs/performance.md,
# perf-thread-balance). OMP_SCHEDULE=static in the environment gives the static blocks
# for a window that would run under the dynamic schedule.
#
# Usage:
#   ./thread_balance_table.sh [--exe <path>] [--threads "N1 N2 ..."] [--rounds N]
#                             [--scale K] [--work-dir <path>] [--python <path>]
#                             [--tsv <file> --machine <name> --program <name>] [--no-run]
#
# --threads defaults to 1, 2, 4, 8 and the machine's performance-core count. --scale
# multiplies the length of the bunch and of the window, and so the slices and the
# electrons, by K at the same peak current: 1.06e7 electrons in 300 slices at K = 1. The
# production lucifer is preferred, found as in run_fel_validation.sh. Where OMP_PLACES and
# OMP_PROC_BIND are not set, the threads are bound to cores and spread. The work directory
# is kept.
#
# --tsv appends the rows of the table to a file, under the names that --machine and
# --program give, in the columns of docs/figures/thread-balance.tsv, which
# docs/figures/thread_balance_figure.py draws. --no-run runs nothing and reads the stats
# files that an earlier run left in --work-dir, for the same --threads and --rounds.
set -o pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../util/locations.sh
source "$SCRIPT_DIR/../../util/locations.sh"
EXE=""; THREADS=""; ROUNDS=3; SCALE=1; WORK_DIR=""; PYTHON=""; TSV=""; MACHINE=""; PROGRAM=""; NO_RUN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --exe)       EXE="$2";      shift 2 ;;
    --threads)   THREADS="$2";  shift 2 ;;
    --rounds)    ROUNDS="$2";   shift 2 ;;
    --scale)     SCALE="$2";    shift 2 ;;
    --work-dir)  WORK_DIR="$2"; shift 2 ;;
    --python)    PYTHON="$2";   shift 2 ;;
    --tsv)       TSV="$2";      shift 2 ;;
    --machine)   MACHINE="$2";  shift 2 ;;
    --program)   PROGRAM="$2";  shift 2 ;;
    --no-run)    NO_RUN=1;      shift ;;
    -h|--help)   sed -n '2,32p' "${BASH_SOURCE[0]}"; exit 0 ;;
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
if [[ -z "$PYTHON" ]]; then
  for candidate in "${LUCIFER_PYTHON:-}" \
                   "$(conda info --base 2>/dev/null)/envs/bmad-fel-validate/bin/python3" \
                   "$(command -v python3 2>/dev/null)"; do
    if [[ -x "$candidate" ]]; then PYTHON="$candidate"; break; fi
  done
fi
if [[ -z "$PYTHON" || ! -x "$PYTHON" ]] || ! "$PYTHON" -c "import h5py" 2>/dev/null; then
  echo "Error: no python3 with h5py found (use --python)." >&2; exit 1
fi
if [[ -n "$TSV" && ( -z "$MACHINE" || -z "$PROGRAM" ) ]]; then
  echo "Error: --tsv needs --machine and --program." >&2; exit 2
fi
if [[ -n "$TSV" ]]; then
  [[ "$TSV" == /* ]] || TSV="$PWD/$TSV"
fi
if [[ $NO_RUN -eq 1 && -z "$WORK_DIR" ]]; then
  echo "Error: --no-run needs --work-dir." >&2; exit 2
fi
if [[ -z "$THREADS" ]]; then
  cores="$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || nproc 2>/dev/null)"
  THREADS="1 2 4 8"
  [[ "$cores" -gt 8 ]] && THREADS="$THREADS $cores"
fi
if [[ -z "$WORK_DIR" ]]; then
  WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/lucifer-thread-balance.XXXXXX")"
fi
mkdir -p "$WORK_DIR" && cd "$WORK_DIR" || exit 1
cp "$SCRIPT_DIR"/thread_balance/* "$LUCIFER_DIR/examples/lcls/lcls.bmad" .
export OMP_PLACES="${OMP_PLACES:-cores}" OMP_PROC_BIND="${OMP_PROC_BIND:-spread}"

echo "lucifer: $EXE"
echo "threads: $THREADS    rounds: $ROUNDS    scale: $SCALE    work directory: $WORK_DIR"

# The keys that --scale changes, at the lengths and the charge of the two input files.
scaled () {   # <value>: the value times the scale
  awk -v v="$1" -v k="$SCALE" 'BEGIN {printf "%.6e", v * k}'
}
n_slice=$((300 * SCALE))
charge="$(scaled 1.704e-12)"
gauss_keys=("beam.sig_z=$(scaled 6.795e-8)")
flat_keys=("beam.z_min=-$(scaled 2.71786e-7)" "beam.z_max=$(scaled 2.71786e-7)")

for nt in $THREADS; do
  [[ $NO_RUN -eq 1 ]] && break
  for round in $(seq "$ROUNDS"); do
    for bunch in gauss flat; do
      name="${bunch}_t${nt}_r${round}"
      [[ "$bunch" == gauss ]] && keys=("${gauss_keys[@]}") || keys=("${flat_keys[@]}")
      env OMP_NUM_THREADS="$nt" "$EXE" "$bunch.toml" run.out_root="$name" window.n_slice="$n_slice" \
          beam.bunch_charge="$charge" "${keys[@]}" > "$name.log" 2>&1 \
        || { echo "Error: $name failed, see $WORK_DIR/$name.log" >&2; exit 1; }
      echo "  $name done"
    done
  done
done

"$PYTHON" - "$ROUNDS" "$TSV" "$MACHINE" "$PROGRAM" $THREADS <<'PYEOF'
import pathlib
import sys

import h5py

rounds, tsv, machine, program = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
threads = [int(t) for t in sys.argv[5:]]
COLUMNS = ("walk", "particle_push", "field_solve", "stats_and_diag", "seam_interlude", "migration",
           "particle_push_threads", "field_solve_threads", "stats_and_diag_threads",
           "interlude_to_bunch", "interlude_track", "interlude_to_slice")
HEAD = """# The times of tests/perf/thread_balance_table.sh, which appends the rows of a run with --tsv, for the
# record perf-thread-balance of docs/performance.md. docs/figures/thread_balance_figure.py draws the
# figure and prints the tables from this file. A row is one bunch of tests/perf/thread_balance/ at one
# number of threads, from the stats file of the fastest of its rounds. machine and program are the names
# that the run was given, bunch is gauss or flat, and schedule is timing/slice_schedule. The other
# columns are records of timing/ in seconds: the wall time of the walk and of five of its phases, the
# time of the loops over slices of three phases summed over the threads, and the three parts of an
# interlude summed over the threads. The columns are separated by tabs.
"""
phases = (("particle_push", "particle push"), ("field_solve", "field solve"), ("stats_and_diag", "statistics"),
          ("seam_interlude", "interludes"), ("migration", "migration"))


def timing(name):
    with h5py.File(name + ".stats.h5") as h:
        t = {k: float(v[()].ravel()[0]) for k, v in h["timing"].items() if v.dtype.kind in "fiu"}
        t["schedule"] = h["timing/slice_schedule"][()].decode().strip() if "slice_schedule" in h["timing"] else "static"
    return t


tsv_rows = []
print()
print("| bunch | threads | schedule | walk | " + " | ".join(label for _, label in phases) +
      " | threads at work in the push |")
print("|---|---|---|---|" + "---|" * (len(phases) + 1))
for bunch, label in (("gauss", "Gaussian"), ("flat", "uniform")):
    for nt in threads:
        t = min((timing(f"{bunch}_t{nt}_r{r}") for r in range(1, rounds + 1)), key=lambda d: d["walk"])
        at_work = ""
        if t.get("particle_push_threads", 0) > 0:
            at_work = f"{t['particle_push_threads'] / t['particle_push']:.1f} of {nt}"
        print(f"| {label} | {nt} | {t['schedule']} | {t['walk']:.1f} s | " + " | ".join(f"{t[k]:.1f} s" for k, _ in phases) +
              f" | {at_work} |")
        tsv_rows.append("\t".join([machine, program, bunch, str(nt), t["schedule"]] +
                                  [f"{t.get(k, 0.0):.3f}" for k in COLUMNS]))
if tsv:
    path = pathlib.Path(tsv)
    if not path.exists():
        path.write_text(HEAD + "\t".join(("machine", "program", "bunch", "threads", "schedule") + COLUMNS) + "\n",
                        encoding="utf-8")
    with path.open("a", encoding="utf-8") as fh:
        fh.write("\n".join(tsv_rows) + "\n")
    print(f"\n{len(tsv_rows)} rows appended to {tsv}")
PYEOF
