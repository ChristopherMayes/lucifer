#!/usr/bin/env python3
"""
Give the cores of a placement of threads for tests/perf/node_field_table.sh, from the
topology that Linux states under /sys.

  python node_topology.py --summary
  python node_topology.py --place k<k>m<m>s<s> [--memory first|interleave|local|remote]
                          [--test-threads N]

A placement is k cores on each last-level cache, m of those caches on each NUMA node and
s sockets, taken in the order of their numbers. A core is counted once, by the lowest of
its hardware threads. With --place the script prints three lines: the number of threads,
the value of OMP_PLACES that binds one thread to each core in the order socket, node,
cache, core, and the NUMA nodes of a memory policy: those of the sockets of the threads
for local, those of the other sockets for remote, and an empty line otherwise.

On a computer whose /sys holds no topology the first line is --test-threads and the two
others are empty, so the caller runs unbound. A placement that the computer cannot give
is an error. The variable NODE_TOPOLOGY_SYS names a directory to read in place of /sys,
for a test of the placements against the tree of another computer.
"""
import argparse
import glob
import os
import pathlib
import re
import sys

SYS = os.environ.get("NODE_TOPOLOGY_SYS", "/sys")
CPU = f"{SYS}/devices/system/cpu"
NODE = f"{SYS}/devices/system/node"


def cpu_list(text):
    """The CPUs of a Linux list such as 0-7,128-135."""
    out = []
    for part in text.strip().split(","):
        if not part:
            continue
        lo, _, hi = part.partition("-")
        out.extend(range(int(lo), int(hi or lo) + 1))
    return out


def read(path):
    return pathlib.Path(path).read_text(encoding="ascii").strip()


def topology():
    """The cores as {socket: {node: {cache: [core, ...]}}}, or None where /sys has none."""
    node_of = {}
    for path in glob.glob(f"{NODE}/node[0-9]*/cpulist"):
        node = int(re.search(r"node(\d+)/cpulist$", path).group(1))
        for cpu in cpu_list(read(path)):
            node_of[cpu] = node
    tree = {}
    for path in glob.glob(f"{CPU}/cpu[0-9]*/topology/thread_siblings_list"):
        cpu = int(re.search(r"cpu(\d+)/topology", path).group(1))
        if cpu != min(cpu_list(read(path))):
            continue
        base = f"{CPU}/cpu{cpu}"
        cache = None
        for index in glob.glob(f"{base}/cache/index[0-9]*"):
            if read(f"{index}/level") == "3":
                cache = min(cpu_list(read(f"{index}/shared_cpu_list")))
        if cache is None or cpu not in node_of:
            return None
        socket = int(read(f"{base}/topology/physical_package_id"))
        tree.setdefault(socket, {}).setdefault(node_of[cpu], {}).setdefault(cache, []).append(cpu)
    return tree or None


def place(tree, k, m, s):
    """The cores of a placement in the order socket, node, cache, core, and its sockets."""
    sockets = sorted(tree)[:s]
    if len(sockets) < s:
        raise SystemExit(f"the computer has {len(tree)} sockets and the placement asks for {s}")
    cores = []
    for socket in sockets:
        for node in sorted(tree[socket]):
            caches = sorted(tree[socket][node])[:m]
            if len(caches) < m:
                raise SystemExit(f"node {node} has {len(tree[socket][node])} last-level caches and the placement asks for {m}")
            for cache in caches:
                held = sorted(tree[socket][node][cache])[:k]
                if len(held) < k:
                    raise SystemExit(f"a last-level cache of node {node} has fewer than {k} cores")
                cores.extend(held)
    return cores, sockets


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--summary", action="store_true", help="print the sockets, nodes, caches and cores")
    ap.add_argument("--place", metavar="k<k>m<m>s<s>")
    ap.add_argument("--memory", default="first", choices=("first", "interleave", "local", "remote"))
    ap.add_argument("--test-threads", type=int, default=0)
    args = ap.parse_args()
    tree = topology()
    if args.summary:
        if tree is None:
            print("topology: none under /sys")
            return
        for socket in sorted(tree):
            for node in sorted(tree[socket]):
                for cache in sorted(tree[socket][node]):
                    cores = sorted(tree[socket][node][cache])
                    print(f"topology: socket {socket} node {node} last-level cache {cache}: cores {cores[0]}-{cores[-1]} ({len(cores)})")
        return
    match = re.fullmatch(r"k(\d+)m(\d+)s(\d+)", args.place or "")
    if not match:
        raise SystemExit("a placement is k<k>m<m>s<s>")
    k, m, s = (int(x) for x in match.groups())
    if tree is None:
        if args.test_threads < 1:
            raise SystemExit("no topology under /sys: give --test-threads")
        print(args.test_threads)
        print()
        print()
        return
    cores, sockets = place(tree, k, m, s)
    nodes = []
    if args.memory == "local":
        nodes = sorted(n for sk in sockets for n in tree[sk])
    elif args.memory == "remote":
        nodes = sorted(n for sk in tree if sk not in sockets for n in tree[sk])
        if not nodes:
            raise SystemExit("the placement holds every socket, so no node is remote")
    print(len(cores))
    print(",".join(f"{{{c}}}" for c in cores))
    print(",".join(str(n) for n in nodes))


if __name__ == "__main__":
    sys.exit(main())
