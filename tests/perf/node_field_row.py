#!/usr/bin/env python3
"""
Append one run of tests/perf/node_field_table.sh to its table, or print the table.

  python node_field_row.py --out <table.tsv> --set <name> --tag <run> --place <placement>
                           --threads <n> --memory <policy> --schedule <name>
  python node_field_row.py --print <table.tsv>
  python node_field_row.py --rusage <file> [--tasks <file>] [--vmstat <file>] -- <command> [<argument> ...]
  python node_field_row.py --thread-times <file> [--place <placement>] [--places <OMP_PLACES>] [--tasks <file>]

A row is read from the files that the run left in the current directory: timing/ and
setup/ of <run>.stats.h5 and, where they exist, the output of perf stat -x , in
<run>.perf and the line of --rusage in <run>.rusage. With --rusage the script runs the
command, waits for it and writes the user time and the system time of the command in
seconds, its minor and major page faults and its largest resident memory as the system
counts it (kB on Linux), and returns the status of the command. With --tasks it also reads,
every five seconds while the command runs, what Linux states under /proc for each thread of
the program lucifer that the command started: the processor of the thread, its user and
system time, its page faults, the times it gave up and lost its processor, and the counts
of the automatic NUMA balancing where the kernel gives them. With --vmstat it writes the
change over the run of the counters of /proc/vmstat that count that balancing and the
migration of pages. Both files are left out on a system without /proc.
The columns are separated by tabs, and the head of the file states them. A time is in
seconds. A column whose name ends in _threads is the time of a loop over slices, or of a
part of it, summed over the threads, and field_solve_wait is the time that the loops of
the field solve waited for their slowest thread. A record that the stats file lacks is
written as 0.

With --print the script prints, for each row, the seconds of the threads in the field
solve and in the stats record for one slice and one step, in microseconds, with the share
of the transforms, which is the form in which rows of different grids and placements are
compared.

With --thread-times the script reads the file that lucifer writes under LUCIFER_THREAD_TIMES,
the time of each thread in the loops of the field solve for every step, and prints what
it holds: the time that the loops waited for their slowest thread, how that time divides
between the thread that took the tail slice of the window and the others, the threads
that were slowest most often, and the time of each thread over the run. --place gives
the NUMA node of a thread, and --places with --tasks joins the threads to the rows of
the file of --tasks by their processors.
"""
import argparse
import glob
import os
import pathlib
import re
import subprocess
import sys

TIMING = ("walk", "run", "particle_push", "field_solve", "stats_and_diag", "slippage", "seam_interlude",
          "field_drift", "particle_push_threads", "field_solve_threads", "field_solve_wait", "field_solve_deposit_threads",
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


PROC = os.environ.get("NODE_FIELD_PROC", "/proc")
VMSTAT = ("numa_", "pgmigrate_", "pgfault", "pgmajfault")
TASK_HEAD = ("elapsed", "tid", "processor", "user_time", "system_time", "minor_faults", "major_faults",
             "voluntary_switches", "involuntary_switches", "numa_faults", "numa_pages_migrated", "numa_preferred_node")


def stat_fields(text):
    """The name of a process and the fields of its stat line that follow the name."""
    name = text[text.index("(") + 1:text.rindex(")")]
    return name, text[text.rindex(")") + 2:].split()


def find_program(root, name="lucifer"):
    """The process of that name whose ancestors include the process root, or None."""
    parent, named = {}, []
    for path in glob.glob(f"{PROC}/[0-9]*/stat"):
        try:
            comm, f = stat_fields(pathlib.Path(path).read_text(encoding="ascii", errors="replace"))
        except (OSError, ValueError):
            continue
        pid = int(path.split("/")[-2])
        parent[pid] = int(f[1])
        if comm == name:
            named.append(pid)
    for pid in named:
        at = pid
        while at in parent and at not in (root, 0):
            at = parent[at]
        if at == root:
            return pid
    return None


def keyed(path, sep):
    """The lines key<sep>value of a file under /proc as a dictionary, empty if it cannot be read."""
    out = {}
    try:
        for line in pathlib.Path(path).read_text(encoding="ascii", errors="replace").split("\n"):
            key, found, value = line.partition(sep)
            if found:
                out[key.strip()] = value.strip()
    except OSError:
        pass
    return out


def task_rows(pid, elapsed, tick):
    """One row for each thread of the process, in the columns of TASK_HEAD."""
    rows = []
    for path in glob.glob(f"{PROC}/{pid}/task/[0-9]*"):
        try:
            _, f = stat_fields(pathlib.Path(f"{path}/stat").read_text(encoding="ascii", errors="replace"))
        except (OSError, ValueError):
            continue
        status = keyed(f"{path}/status", ":")
        sched = keyed(f"{path}/sched", ":")
        # After the name the fields of stat are numbered from 3: minflt 10, majflt 12, utime 14, stime 15, processor 39.
        rows.append([f"{elapsed:.1f}", path.split("/")[-1], f[36], f"{int(f[11]) / tick:.2f}", f"{int(f[12]) / tick:.2f}",
                     f[7], f[9], status.get("voluntary_ctxt_switches", ""), status.get("nonvoluntary_ctxt_switches", ""),
                     sched.get("total_numa_faults", ""), sched.get("numa_pages_migrated", ""),
                     sched.get("numa_preferred_nid", "")])
    return rows


def vmstat():
    return {k: int(v) for k, v in keyed(f"{PROC}/vmstat", " ").items() if k.startswith(VMSTAT) and v.isdigit()}


def rusage(path, command, tasks=None, vmstat_out=None):
    """Run the command and write what the system charged to it."""
    import resource
    import time

    before = vmstat() if vmstat_out else {}
    start = time.time()
    child = subprocess.Popen(command)
    pid, rows = None, []
    while True:
        try:
            status = child.wait(timeout=5.0 if tasks else None)
            break
        except subprocess.TimeoutExpired:
            pid = pid or find_program(child.pid)
            if pid:
                rows += task_rows(pid, time.time() - start, os.sysconf("SC_CLK_TCK"))
    if tasks and rows:
        pathlib.Path(tasks).write_text("\n".join("\t".join(r) for r in [list(TASK_HEAD)] + rows) + "\n", encoding="utf-8")
    after = vmstat() if vmstat_out else {}
    if after:
        pathlib.Path(vmstat_out).write_text("".join(f"{k}\t{after[k] - before.get(k, 0)}\n" for k in sorted(after)),
                                            encoding="utf-8")
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    pathlib.Path(path).write_text(f"{r.ru_utime:.3f} {r.ru_stime:.3f} {r.ru_minflt} {r.ru_majflt} {r.ru_maxrss}\n",
                                  encoding="utf-8")
    return status


def show(path):
    lines = [x for x in pathlib.Path(path).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = lines[0].split("\t")
    print("| run | threads | memory | schedule | walk | field solve | of it wait | statistics | solve, a slice a step "
          "| of it transforms | statistics, a slice a record | of it field | instructions a cycle | system over user time "
          "| minor faults |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for line in lines[1:]:
        r = dict(zip(head, line.split("\t")))
        f = {k: float(r.get(k) or 0) for k in TIMING + PERF + RUSAGE}     # A table of an earlier script lacks a column.
        slices = max(float(r["slices"]), 1.0)
        solve = 1e6 * f["field_solve_threads"] / (slices * max(f["field_solve_regions"], 1.0))
        stats = 1e6 * f["stats_and_diag_threads"] / (slices * max(f["stats_and_diag_regions"], 1.0))
        fft = f["field_solve_transform_threads"] / f["field_solve_threads"] if f["field_solve_threads"] > 0 else 0.0
        fld = f["stats_field_threads"] / f["stats_and_diag_threads"] if f["stats_and_diag_threads"] > 0 else 0.0
        ipc = f"{f['instructions:u'] / f['cycles:u']:.2f}" if f["cycles:u"] > 0 else ""
        system = f"{f['system_time'] / f['user_time']:.3f}" if f["user_time"] > 0 else ""
        print(f"| {r['tag']} | {r['threads']} | {r['memory']} | {r['schedule'] if r['schedule'] != 'program' else r['slice_schedule'] or 'program'} | {f['walk']:.1f} s "
              f"| {f['field_solve']:.1f} s | {f['field_solve_wait']:.1f} s | {f['stats_and_diag']:.1f} s | {solve:.0f} us | {fft:.2f} | {stats:.0f} us "
              f"| {fld:.2f} | {ipc} | {system} | {f['minor_faults']:.3g} |")


def threads(path, place, places, tasks):
    """Print what the file of LUCIFER_THREAD_TIMES holds."""
    rows = [x.split("\t") for x in pathlib.Path(path).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    if not rows:
        print("no step in the file")
        return
    tail = [int(r[1]) for r in rows]
    us = [[int(v) for v in r[2:]] for r in rows]
    n, steps = len(us[0]), len(us)
    mean = [sum(u) / n for u in us]
    slow = [max(range(n), key=u.__getitem__) for u in us]
    excess = [u[s] - m for u, s, m in zip(us, slow, mean)]
    second = [sorted(u)[-2] - m if n > 1 else 0.0 for u, m in zip(us, mean)]
    wait = sum(excess)
    match = re.fullmatch(r"k(\d+)m(\d+)s(\d+)", place or "")
    per_node = int(match.group(1)) * int(match.group(2)) if match else n
    node = [i // per_node for i in range(n)]
    print(f"steps {steps}, threads {n}, thread time {1e-6 * sum(map(sum, us)):.1f} s, mean of a thread in a step {sum(mean) / steps:.0f} us")
    print(f"wait for the slowest thread {1e-6 * wait:.2f} s, with the slowest left out {1e-6 * sum(second):.2f} s")
    ratio = sorted(e / m for e, m in zip(excess, mean) if m > 0)
    if ratio:
        print(f"slowest thread over the mean, less one: median {ratio[len(ratio) // 2]:.2f}, nine tenths below {ratio[(9 * len(ratio)) // 10]:.2f}")
    with_tail = [i for i in range(steps) if 0 <= tail[i] < n]
    if with_tail:
        is_tail = [i for i in with_tail if slow[i] == tail[i]]
        same_node = [i for i in with_tail if node[slow[i]] == node[tail[i]]]
        over = sum(us[i][tail[i]] - mean[i] for i in with_tail)
        print(f"the tail thread is the slowest in {len(is_tail)} of {len(with_tail)} steps, which hold {1e-6 * sum(excess[i] for i in is_tail):.2f} s of the wait")
        print(f"the slowest thread is on the NUMA node of the tail thread in {len(same_node)} steps, which hold {1e-6 * sum(excess[i] for i in same_node):.2f} s")
        print(f"the tail thread less the mean, summed over the steps: {1e-6 * over:.2f} s")
    total = [1e-6 * sum(u[i] for u in us) for i in range(n)]
    count = [slow.count(i) for i in range(n)]
    held = [1e-6 * sum(e for e, s in zip(excess, slow) if s == i) for i in range(n)]
    top = sorted(range(n), key=lambda i: -held[i])[:8]
    print("threads that hold most of the wait: " + ", ".join(f"{i} ({count[i]} steps, {held[i]:.2f} s)" for i in top))
    for k in sorted(set(node)):
        mine = [i for i in range(n) if node[i] == k]
        print(f"NUMA node {k}: threads {mine[0]}-{mine[-1]}, mean time of a thread {sum(total[i] for i in mine) / len(mine):.2f} s, "
              f"slowest in {sum(count[i] for i in mine)} steps, {sum(held[i] for i in mine):.2f} s of the wait")
    last = {}
    cores = [int(c) for c in re.findall(r"\d+", places or "")]
    if tasks and pathlib.Path(tasks).exists() and len(cores) == n:
        lines = [x.split("\t") for x in pathlib.Path(tasks).read_text(encoding="utf-8").split("\n") if x]
        for r in lines[1:]:
            last[r[2]] = r       # The rows are in the order of the samples, so the last of a processor stays.
    print("thread\tnode\tsolve_s\tslowest_steps\twait_s" + ("\t" + "\t".join(TASK_HEAD[2:]) if last else ""))
    for i in range(n):
        extra = "\t" + "\t".join(last.get(str(cores[i]), [""] * len(TASK_HEAD))[2:]) if last else ""
        print(f"{i}\t{node[i]}\t{total[i]:.2f}\t{count[i]}\t{held[i]:.2f}{extra}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--print", dest="show", metavar="TABLE")
    ap.add_argument("--rusage", metavar="FILE")
    ap.add_argument("--tasks", metavar="FILE")
    ap.add_argument("--vmstat", metavar="FILE")
    ap.add_argument("--thread-times", metavar="FILE")
    ap.add_argument("--places")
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
        sys.exit(rusage(args.rusage, args.command, args.tasks, args.vmstat))
    if args.thread_times:
        threads(args.thread_times, args.place, args.places, args.tasks)
        return
    if args.show:
        show(args.show)
    else:
        row(args)


if __name__ == "__main__":
    main()
