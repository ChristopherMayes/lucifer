#!/usr/bin/env python3
"""
Examples conformance: the feature list, the matrix and the directories must agree.

docs/index.md declares what the program does and examples/README.md says which example
shows each declared feature. Neither statement is checkable on its own, and a feature
that quietly loses its example reads exactly like one that never had it. Seven assertions:

  1. Every Features bullet is represented by a matrix row. The row's name carries the
     bullet's own bold lead phrase, so the two files use one vocabulary.
  2. No matrix row invents a feature: a row either carries a bullet's lead phrase or
     names something the Features prose says.
  3. Every directory a matrix row points at exists. A row with no link at all is
     allowed only in the two documented prose forms below. A planned row has no
     directory yet and says what it waits on.
  4. Every example directory carries a README and an input file, with lucifer.toml the primary
     name wherever a reader rather than a runner picks the input file.
  5. Every input file fenced into a generated page is byte-identical to the file on disk,
     which is what makes the pages copy-paste safe. A file of the example's directory is
     named by its name, and a lattice outside it by its path from examples/ upward.
  6. Every generated page's figure exists.
  7. Every input file a README names as lucifer_<name>.<suffix> exists in its directory,
     so a command the README shows runs as written. Names left from an older format,
     lucifer_detuned.in for lucifer_detuned.toml, stood in nine READMEs unnoticed.

Nothing here runs the program, so it is also the part of the validation suite that a machine with
no Fortran build can run.

Usage:

  check_examples.py [--lucifer-dir <dir>]

Exits nonzero on any problem.
"""

import argparse
import re
import sys
from pathlib import Path

from checkrec import purpose, record

PURPOSE = (
    "The section checks that the examples of the tree agree with what the manual states about "
    "them. The validation suite first generates the page of every example from its directory and "
    "requires each generated page to be identical to the committed one, and it requires every "
    "committed page to have an example that generates it. The script then compares the list of "
    "features of `docs/index.md`, the table of `examples/README.md` that names the example of "
    "each feature, the directories of `examples` and the generated pages. No part of the section "
    "runs the program.")
PROBLEMS = (
    "The value is the number of disagreements that the script finds: a feature of the list "
    "without a row of the table, a row that names no feature of the list, a row whose directory "
    "does not exist, a planned example that has a directory already or that does not state what "
    "it waits for, a directory without a `README.md` or without an input file, an input file "
    "that a README names and that is not in its directory, a file quoted on a generated page "
    "that differs from the file itself, and a figure of a generated page that does not exist. "
    "The bound is zero, since each disagreement is a statement of the manual that the tree "
    "contradicts.")

# A Shown-by cell with no directory link is allowed only where the feature has no
# directory. Both forms are spelled out here so that a third one cannot appear by
# accident. A third form is added to this list or not at all.
PROSE_CELLS = ("Demonstrated inline, below", "Every example writes one")

FENCE = re.compile(r"^### `([^`]+)`\n\n(?:\{download\}`[^`\n]*`\n\n)?```[a-z]*\n(.*?)\n```", re.S | re.M)
# A figure of a page, as an image or as a figure directive with its caption.
FIGURE = re.compile(r"^(?:!\[[^\]]*\]\(([^)]+\.svg)\)|:::\{figure\}\s+(\S+\.svg))", re.M)

# The generated index page, whose source is examples/README.md rather than one
# example directory. report_examples.py names it, and the two must agree.
INDEX_NAME = "examples"
LINKED_DIR = re.compile(r"\]\(([A-Za-z0-9_]+)/\)")


def section(text, start, end, where):
    if start not in text:
        raise SystemExit(f"{where}: no {start!r} heading")
    body = text.split(start, 1)[1]
    return body.split(end, 1)[0] if end and end in body else body


def lead_phrases(features, where):
    """The bold lead of every Features bullet, which is the name the matrix must use."""
    out = []
    for line in features.splitlines():
        if not line.startswith("- "):
            continue
        m = re.search(r"\*\*(.+?)\*\*", line)
        if not m:
            raise SystemExit(f"{where}: Features bullet without a bold lead phrase: "
                             f"{line[:60]!r}")
        out.append(m.group(1).strip().rstrip(".").rstrip(","))
    if not out:
        raise SystemExit(f"{where}: no Features bullets")
    return out


def rows(table, where, want_cols=2):
    """(name, cell) for each body row of a pipe table."""
    out = []
    for line in table.splitlines():
        s = line.strip()
        if not s.startswith("|") or s.startswith("|---"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if len(cells) != want_cols:
            raise SystemExit(f"{where}: row has {len(cells)} cells, expected {want_cols}: "
                             f"{s[:70]!r}")
        if cells[0] in ("Feature", "Planned", "Example"):
            continue
        out.append((cells[0], cells[1]))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--lucifer-dir", default=str(Path(__file__).resolve().parents[2]),
                   help="The lucifer directory (default: two levels above this script)")
    args = p.parse_args()

    luc = Path(args.lucifer_dir)
    ex = luc / "examples"
    index_md = luc / "docs" / "index.md"
    matrix_md = ex / "README.md"
    pages = luc / "docs" / "generated" / "examples"

    purpose(PURPOSE)
    problems = []
    idx_text = index_md.read_text()
    mtx_text = matrix_md.read_text()

    features = section(idx_text, "## Features", "## Known missing features", index_md)
    leads = lead_phrases(features, index_md)
    matrix = section(mtx_text, "## What each feature is exemplified by", "## Planned examples",
                     matrix_md)
    planned = section(mtx_text, "## Planned examples", "## What a run writes", matrix_md)

    matrix_rows = rows(matrix, f"{matrix_md} matrix")
    planned_rows = rows(planned, f"{matrix_md} planned")

    dirs = sorted(d.name for d in ex.iterdir() if d.is_dir())

    # 1. Every bullet is represented.
    def norm(s):
        return s.lower()
    for lead in leads:
        if not any(norm(lead) in norm(name) for name, _ in matrix_rows):
            problems.append(f"Features bullet {lead!r} has no matrix row naming it")

    # 2. No row invents a feature.
    # The list's words alone: a bullet may link a word to the glossary.
    feat_prose = norm(re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", re.sub(r"\*\*", "", features)))
    for name, _ in matrix_rows:
        if any(norm(lead) in norm(name) for lead in leads):
            continue
        if norm(name) in feat_prose:
            continue
        problems.append(f"matrix row {name!r} names nothing the Features list declares")

    # 3. Every row points somewhere real.
    for name, cell in matrix_rows:
        linked = LINKED_DIR.findall(cell)
        if not linked:
            if cell not in PROSE_CELLS:
                problems.append(f"matrix row {name!r} links no example directory and is "
                                f"not one of the documented prose forms: {cell!r}")
            continue
        for d in linked:
            if d not in dirs:
                problems.append(f"matrix row {name!r} points at examples/{d}/, which does "
                                "not exist")

    # 3b. A planned feature must not already have a directory, and must say what it waits on.
    for name, cell in planned_rows:
        if not cell:
            problems.append(f"planned row {name!r} does not say what it waits on")
        for d in LINKED_DIR.findall(name) + LINKED_DIR.findall(cell):
            if d in dirs:
                problems.append(f"planned row {name!r} names examples/{d}/, which exists: "
                                "a planned example with a directory is a contradiction")

    # 4. Every directory is a complete example. A directory run by hand carries
    # lucifer.toml as its primary input file. One with its own runner may name its input files by
    # role instead, since the runner rather than the reader chooses them.
    for d in dirs:
        if not (ex / d / "README.md").is_file():
            problems.append(f"examples/{d}/ has no README.md")
        inputs = sorted(f.name for f in (ex / d).glob("lucifer*.toml"))
        if not inputs:
            problems.append(f"examples/{d}/ has no lucifer*.toml input file")
        elif "lucifer.toml" not in inputs and not (ex / d / "run.sh").is_file():
            problems.append(f"examples/{d}/ has no lucifer.toml and no run.sh to name its "
                            f"input files for it: {inputs}")
        # 7. The input files a README names exist.
        readme = ex / d / "README.md"
        if readme.is_file():
            for name in sorted(set(re.findall(r"\b(lucifer_[a-z0-9_]+\.[a-z]+)\b", readme.read_text()))):
                if not (ex / d / name).is_file():
                    problems.append(f"examples/{d}/README.md names {name}, which is not a file there")

    # 5 and 6. The generated pages quote the real files, and their figures exist.
    n_fenced = 0
    if not pages.is_dir():
        problems.append(f"{pages} does not exist: run report_examples.py")
    else:
        for page in sorted(pages.glob("*.md")):
            name = page.stem
            text = page.read_text()
            src_dir = ex if name == INDEX_NAME else ex / name
            if name != INDEX_NAME:
                if not (src_dir).is_dir():
                    problems.append(f"generated page {page.name} has no example directory")
                    continue
                # A page requires a figure exactly when it references one, so the two
                # statements cannot disagree. A page with no figure is a choice that
                # report_examples.py records, and this check does not treat it as an
                # omission.
                for fig_name in (a or b for a, b in FIGURE.findall(text)):
                    if not (pages / fig_name).is_file():
                        problems.append(f"generated page {page.name} references "
                                        f"{fig_name}, which does not exist: run "
                                        "run_examples.sh")
            for fname, body in FENCE.findall(text):
                # A page also shows a lattice outside its directory that its run uses, under
                # the path from the directory above examples/, as examples/aramis.bmad.
                shared = fname.startswith("examples/")
                src = luc / fname if shared else src_dir / fname
                if not src.is_file():
                    problems.append(f"{page.name} fences {fname}, which is not a file in "
                                    f"{luc if shared else src_dir}")
                    continue
                if body.rstrip("\n") != src.read_text().rstrip("\n"):
                    problems.append(f"{page.name} fences {fname} but the text differs from "
                                    "the file: regenerate with report_examples.py")
                n_fenced += 1

    print(f"  examples: {len(dirs)} directories, {len(leads)} declared features, "
          f"{len(matrix_rows)} matrix rows, {len(planned_rows)} planned, "
          f"{n_fenced} fenced files verified")
    for msg in problems:
        print(f"  PROBLEM: {msg}")
    record("examples conformance problems", len(problems), 0, "max", not problems, why=PROBLEMS)
    if problems:
        print(f"examples conformance: FAIL ({len(problems)} problem(s))")
        return 1
    print("checks: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
