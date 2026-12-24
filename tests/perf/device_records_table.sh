#!/bin/bash
#
# device_records_table.sh measures what a stats record adds to a run on the Metal backend,
# on two input files of the device table in docs/performance.md: the 96-slice window of
# sase_96x8192.toml, and steady_1x8192.toml with 1048576 particles. Each runs without a
# record inside the segment (run.comb_ds_save = -1), and with a record at every step
# (0) under run.device_stats = "host" and "device". The three run in turn, five times,
# and the table takes the run with the shortest walk of each.
#
# Usage:
#   ./device_records_table.sh [--exe <path>] [--workers N] [--work-dir <path>] [--python <path>]
#
# The production lucifer is preferred, found as in run_fel_validation.sh. The work
# directory is kept. A build with no device backend refuses the runs, which this script
# reports and stops on.
set -o pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../util/locations.sh
source "$SCRIPT_DIR/../../util/locations.sh"

EXE=""; WORKERS=""; WORK_DIR=""; PYTHON=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --exe)       EXE="$2";      shift 2 ;;
    --workers)   WORKERS="$2";  shift 2 ;;
    --work-dir)  WORK_DIR="$2"; shift 2 ;;
    --python)    PYTHON="$2";   shift 2 ;;
    -h|--help)   sed -n '2,16p' "${BASH_SOURCE[0]}"; exit 0 ;;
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
if [[ -z "$PYTHON" || ! -x "$PYTHON" ]]; then
  echo "Error: no python3 with the lucifer package found (use --python)." >&2; exit 1
fi
if [[ -z "$WORKERS" ]]; then
  WORKERS="$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || nproc 2>/dev/null)"
fi
if [[ -z "$WORK_DIR" ]]; then
  WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/device_records.XXXXXX")"
fi
mkdir -p "$WORK_DIR"
cp "$SCRIPT_DIR/../bmad/aramis_1seg.bmad" "$WORK_DIR/"
cd "$WORK_DIR" || exit 1

echo "  lucifer:  $EXE"
echo "  workers:  $WORKERS (CPU threads)"
echo "  workdir:  $WORK_DIR"
echo

# measure <input> <particles> <label> runs one input file fifteen times and prints its rows.
measure () {
  local c="$1" np="$2" label="$3" rep v comb stats tag
  for rep in 1 2 3 4 5; do
    for v in none host device; do
      comb=0; stats="$v"
      [[ "$v" == none ]] && { comb=-1; stats=device; }
      tag="${c}_${v}_$rep"
      # device and device_stats go into [run], after the key of the comb.
      sed "s/^out_root = .*/out_root = \"$tag\"/; s/^n_particle = .*/n_particle = $np/" \
        "$SCRIPT_DIR/$c.toml" | awk -v comb="$comb" -v stats="$stats" \
        '/^comb_ds_save = /{ print "comb_ds_save = " comb; print "device = \"metal\"";
                             print "device_stats = \"" stats "\""; next } { print }' > "$tag.toml"
      if ! env OMP_NUM_THREADS="$WORKERS" "$EXE" "$tag.toml" > "$tag.log" 2>&1; then
        echo "  $tag failed; see $WORK_DIR/$tag.log" >&2; exit 1
      fi
    done
  done
  for v in none host device; do
    for rep in 1 2 3 4 5; do
      "$PYTHON" -m lucifer.stats "${c}_${v}_$rep.stats.h5" timing/walk timing/stats_and_diag \
        timing/device_busy | tr '\n' ' '
      echo
    done | sort -n | head -n 1 | awk -v l="$label" -v v="$v" \
      '{ printf "  %-14s %-8s %8.3f s %8.3f s %8.3f s\n", l, v, $1, $2, $3 }'
  done
}

printf '  %-14s %-8s %10s %10s %10s\n' "slices x np" "records" "walk" "stats" "busy"
measure sase_96x8192 8192 "96 x 8192"
measure steady_1x8192 1048576 "1 x 1048576"
echo
echo "Outputs kept in: $WORK_DIR"
