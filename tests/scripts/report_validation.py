#!/usr/bin/env python3
"""
Generate docs/generated/validation-measured.md from validation results files.

The levels in the documentation are written by the validation suite that produces them, and not
by hand. Run the validation suite on each build with --results, then point this script at both
files.

The output is deterministic: the same results in give the same bytes out. Nothing time
dependent, machine dependent or path dependent is written, because the keystone suite
regenerates this file and requires the diff to be empty. A timestamp would fail that
check on every run.

Usage:

  report_validation.py --debug <results> --production <results> --out <file.md>

The results files are written by run_fel_validation.sh --results, one record per line:

  build|<flavor>
  section|<name>|<outcome>[|<reason>]
  tier|<key>|<level>|<outcome>|<description>
  tiernote|<json>
  tierpurpose|<json>
  check|<json>
  purpose|<json>

A tier line is one comparison of compare_fel.py. A tiernote line gives the tolerance of a
tier and the statement of what the tier runs, of the origin of its level and of the reason
for its tolerance, and the tierpurpose line gives the paragraphs on what every tier
compares, as a list. The page gives the paragraphs over the table of the tiers, the
tolerance in a column of its own and the statements as numbered notes under the table. The
two builds must record the same tolerances, statements and paragraphs, and a difference is
refused.
A results file without these lines is written as a table of four columns.

A check line is one check a section's script made, written by checkrec.record() with
the section, the check's name, the value it measured, the bound it held the value to,
how (max, min, range, equal or bool) and whether it passed. The two builds' records are
paired by section and name. A name recorded twice in one build, or recorded in one
build and not the other, is refused, since a table that silently dropped a check would
say less than it claims.

A check may carry a statement of what its value is, what it is compared with and the
reason for the bound, and the key of a group of its section. A purpose line is the
paragraph of a section or of a group, written by checkrec.purpose() and
checkrec.group(). The page gives the paragraph under the heading of the section or of
the group, and the statements as a numbered list of notes under the table, whose last
column gives the number of the note of each check. The checks of a table that share a
statement share its note. The two builds must record the same statements, groups and
paragraphs, and a difference is refused. A section that records no statement is written
as a table of four columns.

A results file with a section recorded as anything but pass is refused. The device
section skips on a build with no usable backend, as on a Linux CI runner. A table
written from such a file would name one section fewer while claiming to list them all.
So the generated table comes from a full local run on both builds. A run under
run_fel_validation.sh --no-sections, which the Linux CI job's debug build takes on a pull
request, records every section as skipped with the reason "not run: --no-sections", and is
refused with a message naming the option.

A number is written by level_number.write_number(), which refuses a number that
level_number.read_number() does not return at its printed digits. A program that takes a
number from the page reads it with read_number().
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from level_number import NBSP, write_number  # noqa: E402

# The significant digits of a check's value and of a tier's level.
CHECK_DIGITS = 5
TIER_DIGITS = 7


def read_results(path):
    """Parse one results file into {'build':…, 'sections':[…], 'tiers':[…], 'checks':[…]}."""
    out = {"build": None, "sections": [], "tiers": [], "checks": [], "purposes": [],
           "tiernotes": {}, "tierpurpose": None}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        kind, _, rest = line.partition("|")
        if kind == "check":
            try:
                row = json.loads(rest)
            except json.JSONDecodeError as exc:
                raise SystemExit(f"{path}: a check record is not JSON: {rest[:80]} ({exc})")
            for key in ("section", "name", "value", "bound", "kind", "pass"):
                if key not in row:
                    raise SystemExit(f"{path}: a check record lacks {key!r}: {rest[:80]}")
            out["checks"].append(row)
            continue
        if kind == "purpose":
            try:
                row = json.loads(rest)
            except json.JSONDecodeError as exc:
                raise SystemExit(f"{path}: a purpose record is not JSON: {rest[:80]} ({exc})")
            for key in ("section", "group", "title", "text"):
                if key not in row:
                    raise SystemExit(f"{path}: a purpose record lacks {key!r}: {rest[:80]}")
            out["purposes"].append(row)
            continue
        if kind in ("tiernote", "tierpurpose"):
            try:
                row = json.loads(rest)
            except json.JSONDecodeError as exc:
                raise SystemExit(f"{path}: a {kind} record is not JSON: {rest[:80]} ({exc})")
            for key in (("key", "tolerance", "why") if kind == "tiernote" else ("text",)):
                if key not in row:
                    raise SystemExit(f"{path}: a {kind} record lacks {key!r}: {rest[:80]}")
            if kind == "tierpurpose":
                if out["tierpurpose"] is not None:
                    raise SystemExit(f"{path}: the paragraphs of the tiers are recorded twice")
                if not isinstance(row["text"], list):
                    raise SystemExit(f"{path}: the paragraphs of the tiers are not a list")
                out["tierpurpose"] = row["text"]
            elif row["key"] in out["tiernotes"]:
                raise SystemExit(f"{path}: the statement of the tier {row['key']!r} is recorded twice")
            else:
                out["tiernotes"][row["key"]] = row
            continue
        f = rest.split("|")
        if kind == "build":
            out["build"] = f[0]
        elif kind == "section":
            out["sections"].append((f[0], f[1], f[2] if len(f) > 2 else ""))
        elif kind == "tier":
            out["tiers"].append({"key": f[0], "level": f[1], "outcome": f[2],
                                 "desc": f[3] if len(f) > 3 else ""})
        else:
            raise SystemExit(f"{path}: unknown record kind {kind!r}")
    if out["build"] is None:
        raise SystemExit(f"{path}: no build record")
    stray = [k for k in out["tiernotes"] if k not in {t["key"] for t in out["tiers"]}]
    if stray:
        raise SystemExit(f"{path}: a statement is recorded for {', '.join(stray)}, which is no tier "
                         "of the file")
    if any(reason.startswith("not run: --no-sections") for _, _, reason in out["sections"]):
        raise SystemExit(
            f"{path}: this run took --no-sections and ran the refusals and the tiers alone, "
            "with no check\n  section. Write the table from a full run on both builds.")
    skipped = [n for n, outcome, _ in out["sections"] if outcome != "pass"]
    if skipped:
        raise SystemExit(
            f"{path}: this run skipped {', '.join(skipped)}, so it records fewer sections "
            "than a full\n  run and the table would undercount them. Write the table from a "
            "full run on both builds.")
    seen = set()
    for row in out["checks"]:
        key = (row["section"], row["name"])
        if key in seen:
            raise SystemExit(f"{path}: the check {row['name']!r} is recorded twice in section "
                             f"{row['section']!r}, so the two builds cannot be paired by name")
        seen.add(key)
    seen = set()
    for row in out["purposes"]:
        key = (row["section"], row["group"])
        if key in seen:
            what = f"the group {row['group']!r} of" if row["group"] else "the purpose of"
            raise SystemExit(f"{path}: {what} section {row['section']!r} is recorded twice")
        seen.add(key)
    groups = {key for key in seen if key[1]}
    for row in out["checks"]:
        if row.get("group") and (row["section"], row["group"]) not in groups:
            raise SystemExit(f"{path}: the check {row['name']!r} names the group {row['group']!r}, "
                             f"which section {row['section']!r} does not record")
    return out


def fmt(x, trim=False):
    """A value as the table prints it: five significant digits for a float, the integer
    itself, yes or no for a truth value, and nothing for no value. Five digits is what a
    check's level reproduces between two runs of one build. The tier levels keep their
    seven, which they have held run after run. With trim a float that five digits state
    exactly is written without the zeros that end them."""
    if x is None:
        return ""
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        return write_number(x, CHECK_DIGITS, trim)
    if isinstance(x, list):
        return "[" + ", ".join(fmt(v, trim) for v in x) + "]"
    return str(x)


def fmt_bound(row):
    """The bound a check held its value to, with the sense of the comparison. A bound that a
    script states in five digits or fewer is written as it is stated, and one that a script
    computes is rounded to five."""
    kind, bound = row["kind"], row["bound"]
    if kind == "max":
        return f"≤{NBSP}{fmt(bound, trim=True)}"
    if kind == "min":
        return f"≥{NBSP}{fmt(bound, trim=True)}"
    if kind == "range" and isinstance(bound, list) and len(bound) == 2:
        return f"{fmt(bound[0], trim=True)}{NBSP}to{NBSP}{fmt(bound[1], trim=True)}"
    if kind == "equal":
        return f"={NBSP}{fmt(bound, trim=True)}"
    if kind == "bool":
        return "holds"
    return fmt(bound, trim=True)


def cell(text):
    """A text as a cell of a pipe table."""
    return text.replace("|", "\\|")


def table(rows, pmap, section):
    """One table of checks, in the order in which the script recorded them. With a statement
    on any row the table has a last column that gives the number of a note, and the
    statements follow the table as a numbered list, in the order in which they were first
    recorded. The rows that share a statement share its note."""
    notes = []
    for r in rows:
        if r.get("why") and r["why"] not in notes:
            notes.append(r["why"])
    L = []
    if notes:
        L.append("| Check | Debug | Production | Bound | Note |")
        L.append("|---|---:|---:|---|---|")
    else:
        L.append("| Check | Debug | Production | Bound |")
        L.append("|---|---:|---:|---|")
    for r in rows:
        p = pmap[(section, r["name"])]
        dval, pval = fmt(r["value"]), fmt(p["value"])
        mark = "" if r["pass"] and p["pass"] else " (FAILING)"
        dbound, pbound = fmt_bound(r), fmt_bound(p)
        bound = dbound if dbound == pbound else f"{dbound} (debug), {pbound} (production)"
        line = f"| {cell(r['name'])} | {dval}{mark} | {'same' if pval == dval else pval} | {bound} |"
        if notes:
            line += f" {notes.index(r['why']) + 1 if r.get('why') else ''} |"
        L.append(line)
    L.append("")
    if notes:
        L.extend(f"{k}. {why}" for k, why in enumerate(notes, 1))
        L.append("")
    return L


def check_tables(dbg, prod):
    """The per-section tables of checks, debug and production side by side."""
    pmap = {(r["section"], r["name"]): r for r in prod["checks"]}
    dkeys = {(r["section"], r["name"]) for r in dbg["checks"]}
    missing = [k for k in pmap if k not in dkeys] + [k for k in dkeys if k not in pmap]
    if missing:
        raise SystemExit("checks recorded in one build and not the other:\n  "
                         + "\n  ".join(f"{s}: {n}" for s, n in sorted(missing)))
    differ = [(r["section"], r["name"]) for r in dbg["checks"]
              if (r.get("why"), r.get("group")) != (pmap[(r["section"], r["name"])].get("why"),
                                                    pmap[(r["section"], r["name"])].get("group"))]
    if differ:
        raise SystemExit("checks whose statement or group differs between the builds:\n  "
                         + "\n  ".join(f"{s}: {n}" for s, n in sorted(differ)))
    text = {(r["section"], r["group"]): (r["title"], r["text"]) for r in dbg["purposes"]}
    if text != {(r["section"], r["group"]): (r["title"], r["text"]) for r in prod["purposes"]}:
        raise SystemExit("the paragraphs of the sections and of the groups differ between the builds")
    sections = [s for s, _, _ in dbg["sections"]]
    by_section = {s: [r for r in dbg["checks"] if r["section"] == s] for s in sections}
    L = []
    n = 0
    for s in sections:
        rows = by_section[s]
        if not rows:
            continue
        # A label per table, so a page can point at one section's levels.
        L.append(f"(val-levels-{s})=")
        L.append(f"### `{s}`")
        L.append("")
        if (s, None) in text:
            L.append(text[(s, None)][1])
            L.append("")
        own = [r for r in rows if not r.get("group")]
        if own:
            L.extend(table(own, pmap, s))
        # The groups follow in the order in which the script opened them.
        for key in [g for sec, g in text if sec == s and g]:
            L.append(f"(val-levels-{s}-{key})=")
            L.append(f"#### {text[(s, key)][0]}")
            L.append("")
            L.append(text[(s, key)][1])
            L.append("")
            L.extend(table([r for r in rows if r.get("group") == key], pmap, s))
        n += len(rows)
    return L, n


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--debug", required=True, help="Results file from the debug build")
    p.add_argument("--production", required=True, help="Results file from the production build")
    p.add_argument("--out", required=True, help="Markdown file to write")
    args = p.parse_args()

    dbg = read_results(args.debug)
    prod = read_results(args.production)

    for got, want, path in ((dbg["build"], "debug", args.debug),
                            (prod["build"], "production", args.production)):
        if got != want:
            raise SystemExit(f"{path}: expected a {want} build, got {got!r}")

    dkeys = [t["key"] for t in dbg["tiers"]]
    pkeys = [t["key"] for t in prod["tiers"]]
    if dkeys != pkeys:
        raise SystemExit(f"tier sets differ between builds:\n  debug {dkeys}\n  production {pkeys}")

    plevel = {t["key"]: t["level"] for t in prod["tiers"]}
    poutcome = {t["key"]: t["outcome"] for t in prod["tiers"]}
    if (dbg["tiernotes"], dbg["tierpurpose"]) != (prod["tiernotes"], prod["tierpurpose"]):
        raise SystemExit("the tolerances, the statements or the paragraphs of the tiers differ "
                         "between the builds")
    tnotes = dbg["tiernotes"]
    notes = []
    for t in dbg["tiers"]:
        why = tnotes.get(t["key"], {}).get("why")
        if why and why not in notes:
            notes.append(why)

    L = []
    L.append("---")
    L.append("title: Measured levels of the tiers and of the checks")
    L.append("short_title: Measured levels")
    L.append("tags: [record]")
    L.append("---")
    L.append("")
    L.append("<!-- Generated by tests/scripts/report_validation.py. Do not edit. -->")
    L.append("")
    L.append("This page is the record of the levels that the validation suite measures. Every keystone")
    L.append("measures each of them again on the debug build and on the release build, writes this page")
    L.append("from the two runs and requires that it equal the committed page ([](#val-record)). What")
    L.append("each test compares, and the numbers that were measured once and are kept, are recorded in")
    L.append("[](#val-what-is-tested).")
    L.append("")
    L.append("The level of a tier is given to seven significant digits and the value of a check to five. A")
    L.append("number from 0.1 to below 10000 in magnitude is written as a decimal, and any other number as")
    L.append("a mantissa and a power of ten. A bound is written as its script states it, and a bound that")
    L.append("the script computes is rounded to five significant digits.")
    L.append("")
    L.append("(val-levels-tiers)=")
    L.append("## The tiers")
    L.append("")
    L.append("The tiers are given as measured on the build that ran. A digit here moves only when the")
    L.append("physics moves, and the keystone regenerates this file and requires no diff. Each tier's")
    L.append("name links to its figure, the run over Genesis4 with the difference beneath each curve.")
    L.append("")
    L.append('Production levels read "same" where the two builds agree to every printed digit.')
    L.append("Debug and production binaries are never bit-comparable to each other, so the")
    L.append("columns are two independent records rather than a comparison.")
    L.append("")
    for text in dbg["tierpurpose"] or []:
        L.append(text)
        L.append("")
    if tnotes:
        L.append("| Tier | What runs | Debug | Production | Tolerance | Note |")
        L.append("|---|---|---:|---:|---|---|")
    else:
        L.append("| Tier | What runs | Debug | Production |")
        L.append("|---|---|---:|---:|")
    for t in dbg["tiers"]:
        k = t["key"]
        mark = "" if t["outcome"] == "pass" and poutcome[k] == "pass" else " (FAILING)"
        dval, pval = (write_number(float(x), TIER_DIGITS) for x in (t["level"], plevel[k]))
        prod_cell = "same" if pval == dval else pval
        # The tier's name links to its figure on docs/validation.md, which includes
        # docs/generated/validation-figures.md, where the figure's label is.
        line = f"| [`{k}`](#fig-{k.replace('_', '-')}) | {t['desc']} | {dval}{mark} | {prod_cell} |"
        if tnotes:
            # The tolerance as a bound of the level, and the number of the note of the tier.
            row = tnotes.get(k)
            tol = f"≤{NBSP}{fmt(float(row['tolerance']), trim=True)}" if row else ""
            line += f" {tol} | {notes.index(row['why']) + 1 if row else ''} |"
        L.append(line)
    L.append("")
    if notes:
        L.extend(f"{n}. {why}" for n, why in enumerate(notes, 1))
        L.append("")
    L.append("## Check sections")
    L.append("")
    L.append(f"Every section below ran and passed on both builds, {len(dbg['sections'])} in all.")
    L.append("A section that fails stops the run, so an entry here means it passed.")
    L.append("")
    dsec = [s for s, _, _ in dbg["sections"]]
    psec = [s for s, _, _ in prod["sections"]]
    if dsec != psec:
        raise SystemExit(f"section sets differ between builds:\n  debug {dsec}\n  production {psec}")
    for s in dsec:
        L.append(f"- `{s}`")
    L.append("")

    tables, n_checks = check_tables(dbg, prod)
    if tables:
        L.append("## Measured levels of the checks")
        L.append("")
        L.append("Each table below is one check section as its script recorded it: the value each check")
        L.append("measured on each build and the bound it held the value to. The scripts write these")
        L.append('records as they run, and the keystone regenerates them. Production reads "same"')
        L.append("where the two builds agree to every printed digit.")
        L.append("")
        L.append("Where the script of a section states it, the section opens with a paragraph on what it")
        L.append("checks, and the last column of its table gives the number of a note under the table. A")
        L.append("note states what the value of a check is, what it is compared with and the reason for the")
        L.append("bound, and the checks that share a note share its number. A script that records its checks")
        L.append("in parts has a table for each part under a heading of its own.")
        L.append("")
        L.extend(tables)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(L), encoding="utf-8")
    print(f"wrote {args.out}: {len(dbg['tiers'])} tiers, {len(dsec)} check sections, {n_checks} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
