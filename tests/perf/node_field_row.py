#!/usr/bin/env python3
"""
Append one run of tests/perf/node_field_table.sh to its table, or print the table.

  python node_field_row.py --out <table.tsv> --set <name> --tag <run> --place <placement>
                           --threads <n> --memory <policy> --schedule <name>
  python node_field_row.py --print <table.tsv>
  python node_field_row.py --rusage <file> -- <command> [<argument> ...]

A row is read from the files that the run left in the current directory: timing/ and
setup/ of <run>.stats.h5 and, where they exist, the output of perf stat -x , in
<run>.perf and the line of --rusage in <run>.rusage. With --rusage the script runs the
command, waits for it and writes the user time and the system time of the command in
seconds, its minor and major page faults and its largest resident memory as the system
counts it (kB on Linux), and returns the status of the command.
The columns are separated by tabs, and the head of the file states them. A time is in
seconds. A column whose name ends in _threads is the time of a loop over slices, or of a
part of it, summed over the threads. A record that the stats file lacks is written as 0.

With --print the script prints, for each row, the seconds of the threads in the field
solve and in the stats record for one slice and one step, in microseconds, with the share
of the transforms, which is the form in which rows of different grids and placements are
compared.
"""
import argparse
import pathlib
import subprocess
import sys

TIMING = ("walk", "run", "particle_push", "field_solve", "stats_and_diag", "slippage", "seam_interlude",
          "field_drift", "particle_push_threads", "field_solve_threads", "field_solve_deposit_threads",
          "field_solve_transform_threads", "stats_and_diag_threads", "stats_field_threads",
          "stats_reduce_threads", "field_solve_regions", "stats_and_diag_regions")
PERF = ("task-clock:u", "cycles:u", "instructions:u", "cache-references:u", "cache-misses:u")
RUSAGE = ("user_time", "system_time", "minor_faults", "major_faults", "max_resident")
KEYS = ("set", "tag", "place", "threads", "memory", "schedule", "grid", "slices", "slice_schedule")
HEAD = """# The runs of tests/perf/node_field_table.sh, one row a run, written by tests/perf/node_field_row.py.
# set and tag name the run, place is its placement k<k>m<m>s<s> (k cores on each last-level cache, m
# of those caches on each NUMA node, s sockets), memory is first, interleave, local or remote, and
# schedule is program or a value of OMP_SCHEDULE. grid and slices are the transverse grid and the slices of the window.
# The columns from walk to stats_and_diag_regions are records of timing/ of the stats file, in seconds
# or as counts. The next five are the counters of perf stat in user mode, 0 where perf was not found.
# The last five are of the whole process: its user and system time in seconds, its minor and major
# page faults and its largest resident memory as the system counts it. The columns are separated by tabs.
"""


def scalar(h, name):
    if name not in h:
        return 0.0
    return float(h[name][()].ravel()[0])


def row(args):
    import h5py

    with h5py.File(f"{args.tag}.stats.h5") as h:
        times = [scalar(h, f"timing/{k}") for k in TIMING]
        schedule = h["timing/slice_schedule"][()].decode().strip() if "timing/slice_schedule" in h else ""
        grid = int(scalar(h, "setup/grid_n_pts"))
        slices = int(scalar(h, "setup/n_field_plane") * max(scalar(h, "setup/slices_per_plane"), 1.0))
    perf = dict.fromkeys(PERF, 0.0)
    path = pathlib.Path(f"{args.tag}.perf")
    if path.exists():
        for line in path.read_text(encoding="utf-8").split("\n"):
            part = line.split(",")
            if len(part) > 2 and part[2] in perf:
                try:
                    perf[part[2]] = float(part[0])
                except ValueError:
                    pass
    usage = ["0"] * len(RUSAGE)
    path = pathlib.Path(f"{args.tag}.rusage")
    if path.exists():
        usage = path.read_text(encoding="utf-8").split()
    out = pathlib.Path(args.out)
    if not out.exists():
        out.write_text(HEAD + "\t".join(KEYS + TIMING + PERF + RUSAGE) + "\n", encoding="utf-8")
    cells = [args.set, args.tag, args.place, str(args.threads), args.memory, args.schedule, str(grid), str(slices), schedule]
    cells += [f"{t:.4f}" for t in times] + [f"{perf[k]:.6g}" for k in PERF] + usage
    with out.open("a", encoding="utf-8") as fh:
        fh.write("\t".join(cells) + "\n")
    walk = times[TIMING.index("walk")]
    print(f"  {args.tag} done: {args.threads} threads, walk {walk:.1f} s")


def rusage(path, command):
    """Run the command and write what the system charged to it."""
    import resource

    status = subprocess.call(command)
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    pathlib.Path(path).write_text(f"{r.ru_utime:.3f} {r.ru_stime:.3f} {r.ru_minflt} {r.ru_majflt} {r.ru_maxrss}\n",
                                  encoding="utf-8")
    return status


def show(path):
    lines = [x for x in pathlib.Path(path).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = lines[0].split("\t")
    print("| run | threads | memory | schedule | walk | field solve | statistics | solve, a slice a step | of it transforms "
          "| statistics, a slice a record | of it field | instructions a cycle | system over user time | minor faults |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for line in lines[1:]:
        r = dict(zip(head, line.split("\t")))
        f = {k: float(r[k]) for k in TIMING + PERF + RUSAGE}
        slices = max(float(r["slices"]), 1.0)
        solve = 1e6 * f["field_solve_threads"] / (slices * max(f["field_solve_regions"], 1.0))
        stats = 1e6 * f["stats_and_diag_threads"] / (slices * max(f["stats_and_diag_regions"], 1.0))
        fft = f["field_solve_transform_threads"] / f["field_solve_threads"] if f["field_solve_threads"] > 0 else 0.0
        fld = f["stats_field_threads"] / f["stats_and_diag_threads"] if f["stats_and_diag_threads"] > 0 else 0.0
        ipc = f"{f['instructions:u'] / f['cycles:u']:.2f}" if f["cycles:u"] > 0 else ""
        system = f"{f['system_time'] / f['user_time']:.3f}" if f["user_time"] > 0 else ""
        print(f"| {r['tag']} | {r['threads']} | {r['memory']} | {r['schedule'] if r['schedule'] != 'program' else r['slice_schedule'] or 'program'} | {f['walk']:.1f} s "
              f"| {f['field_solve']:.1f} s | {f['stats_and_diag']:.1f} s | {solve:.0f} us | {fft:.2f} | {stats:.0f} us "
              f"| {fld:.2f} | {ipc} | {system} | {f['minor_faults']:.3g} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--print", dest="show", metavar="TABLE")
    ap.add_argument("--rusage", metavar="FILE")
    ap.add_argument("command", nargs="*")
    ap.add_argument("--out")
    ap.add_argument("--set")
    ap.add_argument("--tag")
    ap.add_argument("--place")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--memory")
    ap.add_argument("--schedule")
    args = ap.parse_args()
    if args.rusage:
        sys.exit(rusage(args.rusage, args.command))
    if args.show:
        show(args.show)
    else:
        row(args)


if __name__ == "__main__":
    main()
