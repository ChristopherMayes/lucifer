#!/usr/bin/env python3
"""
Append one run of tests/perf/node_field_table.sh to its table, or print the table.

  python node_field_row.py --out <table.tsv> --set <name> --tag <run> --place <placement>
                           --threads <n> --memory <policy> --schedule <name>
  python node_field_row.py --print <table.tsv>
  python node_field_row.py --rusage <file> [--tasks <file>] [--vmstat <file>] [--pages <file>] [--maps <file>]
                           [--no-huge-pages] -- <command> [<argument> ...]
  python node_field_row.py --thread-times <file> [--place <placement>] [--places <OMP_PLACES>] [--tasks <file>]
                           [--pages <file>]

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
migration of pages. With --pages it asks the kernel, every 2.5 seconds, which NUMA node
holds each page of the arrays whose addresses lucifer wrote to the file of
LUCIFER_THREAD_TIMES (the system call move_pages, which moves nothing where it is given no
nodes): the two tables of the propagator, the two transform buffers of each thread, and
one page in sixteen of the field record in 256 equal parts. With --maps it writes at the
same times, for each mapping of the program that holds 512 kB or more, its addresses, its
resident memory, the part of it in huge pages (smaps) and its pages by node (numa_maps).
The four files are left out on a system without /proc. With --no-huge-pages the command
and what it starts are given no transparent huge pages (prctl, on Linux).
The columns are separated by tabs, and the head of the file states them. A time is in
seconds. A column whose name ends in _threads is the time of a loop over slices, or of a
part of it, summed over the threads, and field_solve_wait is the time that the loops of
the field solve waited for their slowest thread. field_solve_loop_threads and
stats_loop_threads are the threads at work in the loops of the field solve and of the stats
record. A record that the stats file lacks is written as 0. The last four columns are texts
of timing/: what set each of those two numbers, and the numbers of threads that the trial
of each loop timed with the shortest step at each in seconds. A text that the stats file
lacks is written as none.

With --print the script prints, for each row, the seconds of the threads in the field
solve and in the stats record for one slice and one step, in microseconds, with the share
of the transforms, which is the form in which rows of different grids and placements are
compared. The threads of a row are those of the run, followed in parentheses by those at
work in the two loops where they are fewer.

With --thread-times the script reads the file that lucifer writes under LUCIFER_THREAD_TIMES,
the time of each thread in the loops of the field solve for every step, and prints what
it holds: the time that the loops waited for their slowest thread, how that time divides
between the thread that took the tail slice of the window and the others, the threads
that were slowest most often, and the time of each thread over the run. Where the file
holds them it also prints the time of the threads that hold most of the wait against the
median of the threads, in the deposit, in the transforms, in the other passes of the solve
and in the reductions that the thread takes for the stats record, between
the steps at which the tables of the propagator were built again, the plan of the
transform and the thread that planned first, and for each thread the addresses of its
two transform buffers within a page of 4096 bytes, the second counted from the first, and
the working buffer of a transform counted from the first, with the number of steps at
which lucifer wrote it, which is the number of times it moved. --place gives
the NUMA node of a thread, --places with --tasks joins the threads to the rows of the
file of --tasks by their processors, and --pages adds the nodes that held the pages of
each thread's buffers at the last sample.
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
          "stats_reduce_threads", "field_solve_regions", "stats_and_diag_regions", "stats_planes_kept",
          "field_solve_loop_threads", "stats_loop_threads")
PERF = ("task-clock:u", "cycles:u", "instructions:u", "cache-references:u", "cache-misses:u")
RUSAGE = ("user_time", "system_time", "minor_faults", "major_faults", "max_resident")
LOOPS = ("field_solve_loop_threads_from", "stats_loop_threads_from", "field_solve_loop_trial", "stats_loop_trial")
KEYS = ("set", "tag", "place", "threads", "memory", "schedule", "grid", "slices", "slice_schedule")
HEAD = """# The runs of tests/perf/node_field_table.sh, one row a run, written by tests/perf/node_field_row.py.
# set and tag name the run, place is its placement k<k>m<m>s<s> (k cores on each last-level cache, m
# of those caches on each NUMA node, s sockets), memory is first, interleave, local or remote, and
# schedule is program or a value of OMP_SCHEDULE. grid and slices are the transverse grid and the slices of the window.
# The columns from walk to stats_loop_threads are records of timing/ of the stats file, in seconds
# or as counts. The last two of them are the threads at work in the loops of the field solve and of
# the stats record, which the program chooses in a trial and which a key or LUCIFER_PLANE_THREADS sets.
# The next five are the counters of perf stat in user mode, 0 where perf was not found.
# The next five are of the whole process: its user and system time in seconds, its minor and major
# page faults and its largest resident memory as the system counts it.
# The last four are texts of timing/: what set the threads at work in the loops of the field solve and
# in that of the stats record, and the numbers of threads that the trial of each timed, each with the
# shortest of its steps in seconds. The columns are separated by tabs.
"""


def scalar(h, name):
    if name not in h:
        return 0.0
    return float(h[name][()].ravel()[0])


def text(h, name):
    if name not in h:
        return "none"
    return h[name][()].decode().strip() or "none"


def row(args):
    import h5py

    with h5py.File(f"{args.tag}.stats.h5") as h:
        times = [scalar(h, f"timing/{k}") for k in TIMING]
        schedule = h["timing/slice_schedule"][()].decode().strip() if "timing/slice_schedule" in h else ""
        loops = [text(h, f"timing/{k}") for k in LOOPS]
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
        out.write_text(HEAD + "\t".join(KEYS + TIMING + PERF + RUSAGE + LOOPS) + "\n", encoding="utf-8")
    cells = [args.set, args.tag, args.place, str(args.threads), args.memory, args.schedule, str(grid), str(slices), schedule]
    cells += [f"{t:.4f}" for t in times] + [f"{perf[k]:.6g}" for k in PERF] + usage + loops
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


PAGE = 4096
PAGE_HEAD = ("elapsed", "step", "name", "thread", "address", "bytes", "pages", "nodes")
MAP_HEAD = ("elapsed", "start", "end", "resident_kB", "huge_kB", "nodes")
MOVE_PAGES = {"x86_64": 279, "aarch64": 239}       # The number of the system call move_pages.


def notes(path):
    """The arrays of a file of LUCIFER_THREAD_TIMES as {(name, thread): (step, address, bytes)}, the last of each."""
    out = {}
    try:
        with open(path, encoding="ascii", errors="replace") as fh:
            for line in fh:
                if line.startswith("#@"):
                    f = line.rstrip("\n").split("\t")
                    if len(f) == 6:
                        out[(f[2], int(f[3]))] = (int(f[1]), int(f[4]), int(f[5]))
    except (OSError, ValueError):
        pass
    return out


def page_nodes(pid, addresses):
    """The NUMA node of the page at each address of a process, a negative error number where it has none.

    None on a system that is not Linux or whose number of the call is not known here. A call that fails raises OSError.
    """
    import ctypes

    number = MOVE_PAGES.get(os.uname().machine)
    if number is None or not sys.platform.startswith("linux") or not addresses:
        return None
    libc = ctypes.CDLL(None, use_errno=True)
    libc.syscall.restype = ctypes.c_long
    count = len(addresses)
    pages = (ctypes.c_void_p * count)(*addresses)
    status = (ctypes.c_int * count)()
    # With no nodes given the call moves nothing and states where each page lies.
    if libc.syscall(ctypes.c_long(number), ctypes.c_long(pid), ctypes.c_ulong(count), pages, None, status, ctypes.c_long(0)) != 0:
        raise OSError(ctypes.get_errno(), f"move_pages: {os.strerror(ctypes.get_errno())}")
    return list(status)


def page_rows(pid, elapsed, arrays):
    """One row for each array, and for each of 256 parts of the field record, in the columns of PAGE_HEAD."""
    spans = []
    for (name, thread), (step, address, size) in sorted(arrays.items()):
        first, last = address // PAGE, (address + max(size, 1) - 1) // PAGE
        if name == "record":
            parts = 256
            for k in range(parts):
                lo, hi = first + (last + 1 - first) * k // parts, first + (last + 1 - first) * (k + 1) // parts
                spans.append((step, name, k, lo * PAGE, (hi - lo) * PAGE, list(range(lo, hi, 16))))
        else:
            spans.append((step, name, thread, address, size, list(range(first, last + 1))))
    found = page_nodes(pid, [p * PAGE for span in spans for p in span[5]])
    if found is None:
        return []
    rows, at = [], 0
    for step, name, thread, address, size, pages in spans:
        count = {}
        for node in found[at:at + len(pages)]:
            count[node] = count.get(node, 0) + 1
        at += len(pages)
        rows.append([f"{elapsed:.1f}", str(step), name, str(thread), str(address), str(size), str(len(pages)),
                     " ".join(f"{k}:{v}" for k, v in sorted(count.items()))])
    return rows


def map_rows(pid, elapsed):
    """One row for each mapping of the process that holds 512 kB or more, in the columns of MAP_HEAD."""
    by_node = {}
    try:
        for line in pathlib.Path(f"{PROC}/{pid}/numa_maps").read_text(encoding="ascii", errors="replace").split("\n"):
            f = line.split()
            if f and re.fullmatch(r"[0-9a-f]+", f[0]):
                by_node[int(f[0], 16)] = " ".join(x for x in f[1:] if re.fullmatch(r"N\d+=\d+", x))
        text = pathlib.Path(f"{PROC}/{pid}/smaps").read_text(encoding="ascii", errors="replace")
    except OSError:
        return []
    rows, span, held = [], None, {}

    def close():
        if span and held.get("Rss", 0) >= 512:
            rows.append([f"{elapsed:.1f}", span[0], span[1], str(held.get("Rss", 0)), str(held.get("AnonHugePages", 0)),
                         by_node.get(int(span[0], 16), "")])

    for line in text.split("\n"):
        head = re.match(r"([0-9a-f]+)-([0-9a-f]+) ", line)
        if head:
            close()
            span, held = (head.group(1), head.group(2)), {}
        else:
            key, found, value = line.partition(":")
            if found and key in ("Rss", "AnonHugePages"):
                held[key] = int(value.split()[0])
    close()
    return rows


def write_rows(path, head, rows):
    if path and rows:
        pathlib.Path(path).write_text("\n".join("\t".join(r) for r in [list(head)] + rows) + "\n", encoding="utf-8")


def no_huge_pages():
    """Give this process, and what it starts from now on, no transparent huge pages. False where that failed."""
    import ctypes

    if not sys.platform.startswith("linux"):
        return False
    return ctypes.CDLL(None, use_errno=True).prctl(41, 1, 0, 0, 0) == 0        # 41 is PR_SET_THP_DISABLE.


def rusage(path, command, tasks=None, vmstat_out=None, pages=None, maps=None, huge=True):
    """Run the command and write what the system charged to it."""
    import resource
    import time

    if not huge and not no_huge_pages():
        print("node_field_row.py: the transparent huge pages were not turned off", file=sys.stderr)
    before = vmstat() if vmstat_out else {}
    start = time.time()
    child = subprocess.Popen(command)
    pid, rows, page, mapped, sample = None, [], [], [], 0
    while True:
        try:
            status = child.wait(timeout=2.5 if tasks or pages or maps else None)
            break
        except subprocess.TimeoutExpired:
            pid = pid or find_program(child.pid)
            if not pid:
                continue
            elapsed = time.time() - start
            sample += 1
            if tasks and sample % 2 == 0:
                rows += task_rows(pid, elapsed, os.sysconf("SC_CLK_TCK"))
            # A failure of either of these two leaves its file short and the run goes on.
            try:
                if pages:
                    page += page_rows(pid, elapsed, notes(os.environ.get("LUCIFER_THREAD_TIMES", "")))
            except Exception as err:      # pylint: disable=broad-except
                print(f"node_field_row.py: the pages at {elapsed:.1f} s were not read: {err!r}", file=sys.stderr)
            try:
                if maps:
                    mapped += map_rows(pid, elapsed)
            except Exception as err:      # pylint: disable=broad-except
                print(f"node_field_row.py: the mappings at {elapsed:.1f} s were not read: {err!r}", file=sys.stderr)
    write_rows(pages, PAGE_HEAD, page)
    write_rows(maps, MAP_HEAD, mapped)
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
        at_work = (int(f["field_solve_loop_threads"]), int(f["stats_loop_threads"]))
        fewer = f" ({at_work[0]}, {at_work[1]})" if 0 < min(at_work) < int(r["threads"]) else ""
        print(f"| {r['tag']} | {r['threads']}{fewer} | {r['memory']} | {r['schedule'] if r['schedule'] != 'program' else r['slice_schedule'] or 'program'} | {f['walk']:.1f} s "
              f"| {f['field_solve']:.1f} s | {f['field_solve_wait']:.1f} s | {f['stats_and_diag']:.1f} s | {solve:.0f} us | {fft:.2f} | {stats:.0f} us "
              f"| {fld:.2f} | {ipc} | {system} | {f['minor_faults']:.3g} |")


def median(values):
    ordered = sorted(values)
    return ordered[len(ordered) // 2] if ordered else 0.0


def threads(path, place, core_places, tasks, pages=None):
    """Print what the file of LUCIFER_THREAD_TIMES holds."""
    text = pathlib.Path(path).read_text(encoding="utf-8").split("\n")
    rows = [x.split("\t") for x in text if x and not x.startswith("#")]
    if not rows:
        print("no step in the file")
        return
    head = dict(re.findall(r"^# (threads|parts): (\d+)$", "\n".join(text), flags=re.M))
    n = int(head.get("threads", len(rows[0]) - 2))
    parts = int(head.get("parts", 1))
    step_of = [int(r[0]) for r in rows]
    tail = [int(r[1]) for r in rows]
    us = [[int(v) for v in r[2:2 + n]] for r in rows]
    steps = len(us)
    # Under LUCIFER_PLANE_THREADS some threads of the run take no slice. The means and the medians
    # are over the threads at work, which are those with any time in the file.
    work = [i for i in range(n) if any(u[i] for u in us)] or list(range(n))
    mean = [sum(u) / len(work) for u in us]
    slow = [max(range(n), key=u.__getitem__) for u in us]
    excess = [u[s] - m for u, s, m in zip(us, slow, mean)]
    second = [sorted(u)[-2] - m if n > 1 else 0.0 for u, m in zip(us, mean)]
    wait = sum(excess)
    match = re.fullmatch(r"k(\d+)m(\d+)s(\d+)", place or "")
    per_node = int(match.group(1)) * int(match.group(2)) if match else n
    node = [i // per_node for i in range(n)]
    print(f"steps {steps}, threads {n}, at work {len(work)}, thread time {1e-6 * sum(map(sum, us)):.1f} s, "
          f"mean of a thread in a step {sum(mean) / steps:.0f} us")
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
    for k in sorted(set(node[i] for i in work)):
        mine = [i for i in work if node[i] == k]
        print(f"NUMA node {k}: threads {mine[0]}-{mine[-1]}, mean time of a thread {sum(total[i] for i in mine) / len(mine):.2f} s, "
              f"slowest in {sum(count[i] for i in mine)} steps, {sum(held[i] for i in mine):.2f} s of the wait")

    # The arrays that the run wrote: the steps at which the tables moved, and the buffers of each thread.
    arrays, moved, texts, places = {}, [], {}, {}
    for line in text:
        if line.startswith("#="):
            f = line.split("\t", 2)
            if len(f) == 3:
                texts[f[1]] = f[2]
        if line.startswith("#@"):
            f = line.split("\t")
            if len(f) == 6:
                if f[2] == "buffer":
                    # The working buffer of a transform, by its size: every place it took and the step.
                    places.setdefault(int(f[5]), {}).setdefault(int(f[3]), []).append((int(f[1]), int(f[4])))
                    continue
                arrays[(f[2], int(f[3]))] = (int(f[1]), int(f[4]), int(f[5]))
                if f[2] == "exp_k2":
                    moved.append((int(f[1]), int(f[4])))
    if "plan" in texts:
        print(f"the plan of the transform: {texts['plan']}")
    if "first_thread" in texts:
        print(f"the thread that planned first: {texts['first_thread']}")
    for step, address in moved:
        print(f"the propagator lies at {address:#x} from step {step}, {address % PAGE} bytes into a page")

    # The parts of the solve in the threads that hold the wait, between the steps at which the tables moved.
    part = [[[int(v) for v in r[2 + k * n:2 + (k + 1) * n]] for r in rows] for k in range(parts)] if parts >= 3 else []
    if part:
        # A file of an earlier program lacks the fourth part, the reductions for the stats record.
        part = part[:4] + [[[0] * n for _ in rows]] * (4 - len(part[:4]))
        part.append([[a - b - c - d for a, b, c, d in zip(*four)] for four in zip(*part)])
        edges = sorted({step_of[0]} | {step for step, _ in moved if step > step_of[0]}) + [step_of[-1] + 1]
        print("thread\tsteps\tloops_ms\tover_median\tdeposit_ms\tover_median\ttransforms_ms\tover_median\tpasses_ms\tover_median"
              "\trecord_ms\tover_median")
        for i in [t for t in top[:3] if held[t] > 0.02 * 1e-6 * wait]:
            for lo, hi in zip(edges, edges[1:]):
                at = [k for k in range(steps) if lo <= step_of[k] < hi]
                if not at:
                    continue
                cells = []
                for values in (part[0], part[1], part[2], part[4], part[3]):
                    mine = sum(values[k][i] for k in at) / len(at)
                    others = median([sum(values[k][j] for k in at) / len(at) for j in work if j != i])
                    cells += [f"{1e-3 * mine:.2f}", f"{mine / others:.2f}" if others > 0 else ""]
                print(f"{i}\t{lo}-{hi - 1}\t" + "\t".join(cells))

    # Where the working buffers of the transforms of those threads lay, counted from the thread's first buffer.
    for size in sorted(places):
        for i in [t for t in top[:3] if held[t] > 0.02 * 1e-6 * wait and t in places[size] and ("work", t) in arrays]:
            took = places[size][i]
            shown = ", ".join(f"work{address - arrays[('work', i)][1]:+d} from step {step}" for step, address in took[:6])
            print(f"thread {i}, the buffer of {size} bytes, written at {len(took)} steps: {shown}{' ...' if len(took) > 6 else ''}")

    last = {}
    cores = [int(c) for c in re.findall(r"\d+", core_places or "")]
    if tasks and pathlib.Path(tasks).exists() and len(cores) == n:
        lines = [x.split("\t") for x in pathlib.Path(tasks).read_text(encoding="utf-8").split("\n") if x]
        for r in lines[1:]:
            last[r[2]] = r       # The rows are in the order of the samples, so the last of a processor stays.
    where = {}
    if pages and pathlib.Path(pages).exists():
        for r in [x.split("\t") for x in pathlib.Path(pages).read_text(encoding="utf-8").split("\n")[1:] if x]:
            where[(r[2], int(r[3]))] = r[7]      # The last sample of an array stays.
    buffers = [k for k in ("work", "source") if (k, 0) in arrays]
    cols = "thread\tnode\tsolve_s\tslowest_steps\twait_s"
    cols += "".join(f"\t{k}_in_page" for k in buffers) + ("".join(f"\t{k}_nodes" for k in buffers) if where else "")
    cols += "\tsource_from_work" if len(buffers) == 2 else ""
    cols += "".join(f"\tbuffer_{size}_from_work\tbuffer_{size}_notes" for size in sorted(places))
    print(cols + ("\t" + "\t".join(TASK_HEAD[2:]) if last else ""))
    for i in range(n):
        extra = "".join(f"\t{arrays[(k, i)][1] % PAGE if (k, i) in arrays else ''}" for k in buffers)
        if where:
            extra += "".join(f"\t{where.get((k, i), '')}" for k in buffers)
        if len(buffers) == 2:
            extra += f"\t{arrays[('source', i)][1] - arrays[('work', i)][1]}" if ("source", i) in arrays and ("work", i) in arrays else "\t"
        for size in sorted(places):
            took = places[size].get(i, [])
            base = arrays.get(("work", i))
            extra += f"\t{took[-1][1] - base[1]}\t{len(took)}" if took and base else "\t\t"
        if last:
            extra += "\t" + "\t".join(last.get(str(cores[i]), [""] * len(TASK_HEAD))[2:])
        print(f"{i}\t{node[i]}\t{total[i]:.2f}\t{count[i]}\t{held[i]:.2f}{extra}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--print", dest="show", metavar="TABLE")
    ap.add_argument("--rusage", metavar="FILE")
    ap.add_argument("--tasks", metavar="FILE")
    ap.add_argument("--vmstat", metavar="FILE")
    ap.add_argument("--pages", metavar="FILE")
    ap.add_argument("--maps", metavar="FILE")
    ap.add_argument("--no-huge-pages", action="store_true")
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
        sys.exit(rusage(args.rusage, args.command, args.tasks, args.vmstat, args.pages, args.maps, not args.no_huge_pages))
    if args.thread_times:
        threads(args.thread_times, args.place, args.places, args.tasks, args.pages)
        return
    if args.show:
        show(args.show)
    else:
        row(args)


if __name__ == "__main__":
    main()
