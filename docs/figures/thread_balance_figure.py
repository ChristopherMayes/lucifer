#!/usr/bin/env python3
"""
Draw docs/figures/thread-balance.svg, the wall time of the walk against the number of
threads of the record perf-thread-balance of docs/performance.md, and print its tables.

  python docs/figures/thread_balance_figure.py [--tsv <file>] [--out <image>]
  python docs/figures/thread_balance_figure.py --table <machine>

The script holds no measurement. It reads docs/figures/thread-balance.tsv, to which
tests/perf/thread_balance_table.sh --tsv appends the rows of a run and whose head states
its columns. A row is one bunch at one number of threads, under the name of its machine
and of its program: the times of the fastest round, in seconds.

The figure has one panel for each machine of the file that was run at more than one number
of threads. A curve is one bunch under one program, and the dotted line is the time of the
uniform bunch at its smallest number of threads divided by the ratio of the numbers of
threads. With --table the script prints the table of one machine for the page and draws
nothing.

The style and the colors are those of python/lucifer/plot.py, and the figure is written
through lucifer.plot.save. The script is run by hand and the image is committed with its
line of docs/figures/sources.tsv.
"""
import argparse
import pathlib

HERE = pathlib.Path(__file__).parent
PANEL = (4.6, 3.6)
BUNCH = {"gauss": "Gaussian", "flat": "uniform"}
# The phases of the table: the column of the file and the heading of the page.
PHASES = (("walk", "walk"), ("particle_push", "particle push"), ("field_solve", "field solve"),
          ("stats_and_diag", "statistics"), ("seam_interlude", "interludes"))
# The color of a bunch in the series of lucifer.plot, and the line of a program: the first
# program of a machine is drawn dashed and its last solid.
COLOR = {"gauss": 1, "flat": 0}


def read(path):
    """The rows of the file as dicts, numbers where a column holds one."""
    lines = [x for x in pathlib.Path(path).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        row = dict(zip(head, line.split("\t")))
        for key, value in row.items():
            if key not in ("machine", "program", "bunch", "schedule"):
                row[key] = float(value)
        row["threads"] = int(row["threads"])
        rows.append(row)
    return rows


def ordered(values):
    """The distinct values in the order of their first row."""
    return list(dict.fromkeys(values))


def table(rows, machine):
    rows = [r for r in rows if r["machine"] == machine]
    if not rows:
        raise SystemExit(f"no row of the machine {machine!r} in the file")
    out = ["| bunch | threads | program | schedule | " + " | ".join(text for _, text in PHASES) +
           " | threads at work in the push |", "|---|---|---|---|" + "---|" * (len(PHASES) + 1)]
    for bunch in BUNCH:
        for threads in sorted({r["threads"] for r in rows}):
            for r in rows:
                if r["bunch"] != bunch or r["threads"] != threads:
                    continue
                at_work = f"{r['particle_push_threads'] / r['particle_push']:.1f}"
                out.append(f"| {BUNCH[bunch]} | {threads} | {r['program']} | {r['schedule']} | " +
                           " | ".join(f"{r[key]:.1f} s" for key, _ in PHASES) + f" | {at_work} |")
    return "\n".join(out)


def draw(rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator
    import lucifer.plot as lp

    machines = [m for m in ordered(r["machine"] for r in rows)
                if len({r["threads"] for r in rows if r["machine"] == m}) > 1]
    with lp._style():
        fig, axes = plt.subplots(1, len(machines), figsize=(PANEL[0] * len(machines), PANEL[1]),
                                 layout="constrained", squeeze=False)
        for ax, machine in zip(axes[0], machines):
            mine = [r for r in rows if r["machine"] == machine]
            programs = ordered(r["program"] for r in mine)
            for bunch in BUNCH:
                for program in programs:
                    pts = sorted((r["threads"], r["walk"]) for r in mine
                                 if r["bunch"] == bunch and r["program"] == program)
                    if not pts:
                        continue
                    last = program == programs[-1]
                    ax.plot(*zip(*pts), color=lp.COLORS[COLOR[bunch]], ls="-" if last else "--", lw=1.8,
                            marker="o", ms=4, mfc=lp.COLORS[COLOR[bunch]] if last else "white",
                            label=f"{BUNCH[bunch]}, {program}")
            ref = sorted((r["threads"], r["walk"]) for r in mine
                         if r["bunch"] == "flat" and r["program"] == programs[-1])
            if ref:
                t0, w0 = ref[0]
                span = [t0, max(r["threads"] for r in mine)]
                ax.plot(span, [w0 * t0 / t for t in span], color="#888888", ls=":", lw=1.2,
                        label="inversely as the threads")
            ticks = sorted({r["threads"] for r in mine})
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xticks(ticks, [str(t) for t in ticks])
            ax.yaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            ax.minorticks_off()
            ax.set_xlabel("threads")
            ax.set_ylabel("wall time of the walk (s)")
            ax.set_title(machine, fontsize=10)
            ax.legend(frameon=False, fontsize=8.5, loc="lower left")
        lp.save(fig, out)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tsv", default=str(HERE / "thread-balance.tsv"))
    ap.add_argument("--out", default=str(HERE / "thread-balance.svg"))
    ap.add_argument("--table", metavar="MACHINE", help="print the table of one machine and draw nothing")
    args = ap.parse_args()
    rows = read(args.tsv)
    if args.table:
        print(table(rows, args.table))
    else:
        draw(rows, args.out)


if __name__ == "__main__":
    main()
