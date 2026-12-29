#!/usr/bin/env python3
"""
Generate docs/generated/examples/ from the example directories themselves.

Each page carries the example's own README prose, the figure the runner saved, the
case of the example (its lattice and its beam, a section after the prose: the figure of
its line and a card for each group of the program's printout), the
quantities the runner recorded for each of its input files (examples/measured.tsv, one table
per example with a column per input file), and every input file it runs on, fenced verbatim
from the file on disk. The case is written from the same record, in the units a reader
uses, with one column where the input files of an example do not differ. The embedded text is read
rather than transcribed, so an input file shown in the documentation cannot drift from the input file
that runs: editing the input file and regenerating is the only way to change the page.

The output is deterministic. Nothing time dependent, machine dependent or path dependent
is written, because the keystone suite regenerates these files and requires the diff to
be empty. Figures are referenced, never read. A figure's bytes vary with the plotting
library, so run_examples.sh writes them and check_examples.py asserts only that each one
exists.

Usage:

  report_examples.py --examples <dir> --out <dir> [--printouts <dir>] [--downloads <dir>]

Every relative link in a README is rewritten for the page's new depth, and any link form
this script does not recognize is an error rather than a guess. A wrong rewrite would
leave a dead link on the page with no message. The README of an example that the runner
runs ends with a paragraph that links its own page, for a reader on the forge, and the
page leaves that paragraph out.
"""

import argparse
import csv
import math
import os
import re
import subprocess
import sys
import zipfile
from pathlib import Path

# Input files shown on a page, in the order they appear. A run's own input file first,
# then the reference code's input files, then the lattices.
INPUT_GLOBS = ("lucifer.toml", "lucifer[-_]*.toml", "sat-*.toml", "sat-*.in")
LATTICE_GLOBS = ("*.bmad", "*.lat")

# An embedded file is meant to be read on a page. Anything larger is data, not input,
# and belongs in the repository only (examples/bmad_wake/ztable.wake is the case).
MAX_EMBED_BYTES = 4000

# run_examples.sh does not run these, so their pages carry no figure. saturation_demo
# needs the genesis4 binary and its own clock, and it has run.sh and a report of its own.
# lcls_electrons tracks every electron of its window and takes over an hour.
NO_FIGURE = ("saturation_demo", "lcls_electrons")

# The index page's own name. The site serves a page under its file stem, so this cannot
# be index.md: that collides with the site's own index and is served as /index-1.
INDEX_PAGE = "examples.md"

LANG = {".toml": "toml", ".in": "fortran", ".bmad": "fortran", ".lat": "text"}

LINK = re.compile(r"\]\(([^)]+)\)")


def rewrite_links(text, names, where):
    """Retarget a README's relative links for a page in docs/generated/examples/."""
    def sub(m):
        t = m.group(1)
        if t.startswith(("http://", "https://", "#")):
            return m.group(0)
        # A doc page, from a per-directory README (../../docs/x.md) or the index (../docs/x.md),
        # with an optional section anchor on the end (../../docs/x.md#sec-y). The page may be
        # a generated one that the manual lists (../../docs/generated/x.md).
        d = re.fullmatch(r"\.\./(?:\.\./)?docs/((?:generated/)?[A-Za-z0-9._-]+\.md)(#[A-Za-z0-9._-]+)?", t)
        if d:
            return f"](../../{d.group(1)}{d.group(2) or ''})"
        # A section of the index of the examples, from a per-directory README. The index
        # page carries a label for each of its sections, which label_sections() writes.
        i = re.fullmatch(r"\.\./README\.md#([a-z0-9-]+)", t)
        if i:
            return f"]({INDEX_PAGE}#ex-{i.group(1)})"
        # A sibling example, which the index names as a directory.
        s = re.fullmatch(r"([A-Za-z0-9_]+)/", t)
        if s and s.group(1) in names:
            return f"]({s.group(1)}.md)"
        raise SystemExit(f"{where}: unrecognized link target {t!r}. Teach "
                         "report_examples.py this form rather than letting it guess.")
    return LINK.sub(sub, text)


def strip_page_link(body, name, where, required):
    """Return the body of a README without its closing link to its own generated page.

    The README of an example that the runner runs ends with one paragraph that links
    ../../docs/generated/examples/<name>.md, for a reader on the forge. The page is the
    target of that link, so it leaves the paragraph out. Where required, a README without
    the paragraph is an error."""
    paragraphs = body.rstrip("\n").split("\n\n")
    target = f"](../../docs/generated/examples/{name}.md)"
    if target in paragraphs[-1] and "\n" not in paragraphs[-1].strip("\n"):
        return "\n\n".join(paragraphs[:-1]) + "\n"
    if required:
        raise SystemExit(f"{where}: the last paragraph does not link ../../docs/generated/examples/{name}.md, "
                         "the page of the example")
    if target in body:
        raise SystemExit(f"{where}: the link to the page of the example is not the last paragraph")
    return body


def split_title(text, where):
    """Return (title line, body) for a README whose first heading is its title."""
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.startswith("# "):
            return line[2:].strip(), "\n".join(lines[i + 1:]).lstrip("\n")
    raise SystemExit(f"{where}: no '# ' title line")


def gather(d):
    """The input files of one example, deduplicated, in a fixed order."""
    out = []
    for globs in (INPUT_GLOBS, LATTICE_GLOBS):
        found = []
        for g in globs:
            found += [p for p in d.glob(g) if p.is_file()]
        for p in sorted(set(found), key=lambda p: (p.name != "lucifer.toml", p.name)):
            if p not in out:
                out.append(p)
    return out


def front_matter(title, short_title, source, tags):
    """Frontmatter, the generated-by note, and nothing else.

    The tags are the kind of the page, which check_page_kinds.py holds every page of the
    site's contents to. The page of an example is the guide of its README followed by what
    its run measured, and the page that lists the examples is a reference.

    The title lives here rather than as a body heading. The site derives a page's title
    from its first heading when there is no frontmatter, and it removes that heading only
    when the heading leads the file. Every page here opens with the note below, so a body
    heading would be lifted into the title and left in place, and the reader would see it
    twice. YAML also needs the quoting: most of these titles carry a colon."""
    if '"' in title or "\\" in title:
        raise SystemExit(f"{source}: title needs escaping this script does not do: {title!r}")
    return ["---", f'title: "{title}"', f'short_title: "{short_title}"',
            f"tags: [{tags}]", "---", "",
            f"<!-- Generated by {Path(__file__).name} from {source}. Do not edit. -->", ""]


def label_sections(text):
    """The index page's text with a label before each of its sections, (ex-<slug>)=, where
    the slug is the heading as a forge writes its anchor: lower case, spaces as hyphens.
    A README links a section as ../README.md#<slug>, which rewrite_links() retargets."""
    out = []
    for line in text.split("\n"):
        if line.startswith("## "):
            slug = re.sub(r"[^a-z0-9 -]", "", line[3:].strip().lower()).replace(" ", "-")
            out += [f"(ex-{slug})=", line]
        else:
            out.append(line)
    return "\n".join(out)


def shared_lattices(d, files):
    """The lattice files outside the directory d that one of its input files names or that
    one of its own lattice files calls, in the order they are met. The page shows them
    after the files of the directory, so that every lattice of a run can be read on it."""
    found = []
    for f in files:
        text = f.read_text()
        if f.suffix == ".toml":
            targets = re.findall(r'^lattice\s*=\s*"([^"]+)"', text, re.M)
        elif f.suffix == ".bmad":
            targets = re.findall(r"^\s*call,\s*file\s*=\s*(\S+)", text, re.M | re.I)
        else:
            targets = []
        for target in targets:
            path = (d / target).resolve()
            if path.parent != d.resolve() and path.is_file() and path not in found:
                found.append(path)
    return found


def file_anchor(d, path):
    """The label of a file shown on the page of the example d, which a link to the file
    names. A label is unique in the manual, so it carries the name of the example."""
    def slug(name):
        return re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")
    return f"file-{slug(d.name)}-{slug(path.name)}"


# The archives of the examples, which the site offers for download so that a reader needs
# no clone of the repository. They are written by --downloads when the site is built and
# are not committed. An archive unpacks to the directory ARCHIVE_ROOT, in which the files
# stand as they do in examples/, so that an input file finds the lattice that it names.
ARCHIVE_ROOT = "lucifer-examples"
ARCHIVE_ALL = "lucifer-examples.zip"
# The path of the archives from a page of docs/generated/examples/, and of examples/.
DOWNLOADS = "../../downloads"
FROM_PAGE = "../../../examples"
# What an archive leaves out: the record and the runner are the repository's own.
NOT_ARCHIVED = ("measured.tsv", "run_examples.sh", ".gitignore")


def archived_files(ex):
    """The files of the examples directory that an archive may hold: those that git tracks,
    or every file where the directory is an export with no repository, less NOT_ARCHIVED."""
    r = subprocess.run(["git", "ls-files", "--", "."], cwd=ex, capture_output=True, text=True)
    if r.returncode == 0 and r.stdout.strip():
        names = [n for n in r.stdout.split("\n") if n]
    else:
        names = [f.relative_to(ex).as_posix() for f in ex.rglob("*") if f.is_file()]
    return sorted(ex / n for n in names if Path(n).name not in NOT_ARCHIVED)


def write_archive(path, files, ex):
    """One archive of files of the examples directory ex, each under ARCHIVE_ROOT at its
    path from ex. The entries are sorted and carry one fixed time, so that the same files
    give the same archive."""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(set(files)):
            info = zipfile.ZipInfo(f"{ARCHIVE_ROOT}/{f.relative_to(ex).as_posix()}", date_time=(1980, 1, 1, 0, 0, 0))
            info.external_attr = (0o755 if os.access(f, os.X_OK) else 0o644) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, f.read_bytes())


def write_downloads(ex, dirs, out):
    """Write the archive of all the examples and one archive for each example into out. The
    archive of an example holds the files of its directory and every lattice outside it
    that they name, at its own path, so that the example runs from the unpacked archive."""
    out.mkdir(parents=True, exist_ok=True)
    ex = ex.resolve()
    files = archived_files(ex)
    write_archive(out / ARCHIVE_ALL, files, ex)
    for d in dirs:
        own = [f for f in files if d.resolve() in f.parents]
        write_archive(out / f"{d.name}.zip", own + shared_lattices(d, own), ex)
    return 1 + len(dirs)


def embed(page, path, label=None, anchor=None, download=None):
    size = path.stat().st_size
    if size > MAX_EMBED_BYTES:
        raise SystemExit(f"{path}: {size} bytes is too large to embed on a page. Add it "
                         "to the exclusions or shorten it.")
    if anchor:
        page.append(f"({anchor})=")
    page.append(f"### `{label or path.name}`")
    page.append("")
    if download:
        # The file itself, which the site serves beside the text of it below.
        page += [f"{{download}}`{path.name} <{download}>`", ""]
    page.append("```" + LANG.get(path.suffix, "text"))
    page.append(path.read_text().rstrip("\n"))
    page.append("```")
    page.append("")


def read_record(path):
    """{directory: {input: {quantity: (value, unit)}}} from examples/measured.tsv."""
    rec = {}
    if not path.exists():
        return rec
    for row in csv.DictReader(path.open(), delimiter="\t"):
        rec.setdefault(row["directory"], {}).setdefault(row["input"], {})[row["quantity"]] = (row["value"], row["unit"])
    return rec


# The quantities of the record that the table of the case shows and the table of measured
# quantities leaves out. initial_energy, initial_sigma_energy, n_slice and slice_spacing
# are in both.
CASE = ("wavelength", "reference_energy", "gamma0", "photon_energy", "grid_half_width", "current", "current_uniform", "bunch_charge", "bunch_length_rms",
        "norm_emit_x", "norm_emit_y", "initial_sigma_x", "initial_sigma_y", "initial_beta_x",
        "initial_beta_y", "initial_alpha_x", "initial_alpha_y", "initial_sigma_pz", "n_undulator",
        "n_undulator_helical",
        "undulator_period", "undulator_period_min", "undulator_aw", "undulator_aw_min",
        "undulator_length", "undulator_length_min", "n_quadrupole", "quadrupole_k1_min",
        "quadrupole_k1_max", "n_bend", "bend_angle_max", "line_length", "tracked_length", "rho_1d", "gain_length_1d")


def sig(x, n=3):
    """x at n significant figures in plain decimal, 0.100 and 13.7 and 132. A value that
    is not finite is written as the record writes it, nan or inf."""
    if not math.isfinite(x):
        return repr(float(x))
    if x == 0:
        return "0"
    d = n - 1 - math.floor(math.log10(abs(x)))
    y = round(x, d)
    d = n - 1 - math.floor(math.log10(abs(y)))       # 9.996 rounds to 10.0, one digit fewer
    return f"{y:.{max(d, 0)}f}"


def scaled(x, units):
    """x in the first unit of (factor, name) pairs, largest first, in which it is 1 or more.
    A value under a thousandth of the smallest unit is written as a power of ten in the
    unit without a prefix, or in the smallest where the ladder has none."""
    for factor, name in units:
        if abs(x) >= factor:
            return f"{sig(x / factor)} {name}"
    factor, name = units[-1]
    if math.isfinite(x) and x != 0 and abs(x) >= 1e-3 * factor:
        return f"{sig(x / factor)} {name}"
    factor, name = next(((f, u) for f, u in units if f == 1.0), units[-1])
    if x == 0 or not math.isfinite(x):
        return f"{sig(x / factor)} {name}"
    mant, expo = f"{x / factor:.2e}".split("e")
    return f"${mant}\\times10^{{{int(expo)}}}$ {name}"


def plain(text):
    """A string of scaled() without its mathematics, for the alternative text of a figure,
    which is not typeset: 8.33e-37 J for the power of ten that the caption shows."""
    return re.sub(r"\$([-0-9.]+)\\times10\^\{(-?\d+)\}\$", r"\1e\2", text)


def power_of_ten(x):
    mant, expo = f"{x:.1e}".split("e")
    return f"${mant}\\times10^{{{int(expo)}}}$"


def ladder(unit, top, bottom):
    """The SI prefixes of a unit from 10**top down to 10**bottom, as (factor, name) pairs,
    largest first."""
    prefix = {12: "T", 9: "G", 6: "M", 3: "k", 0: "", -3: "m", -6: "µ", -9: "n", -12: "p", -15: "f", -18: "a"}
    return tuple((10.0 ** e, prefix[e] + unit) for e in range(top, bottom - 1, -3))


METRE, MILLI, MICRO, NANO = ((1.0, "m"),), ((1e-3, "mm"),), ((1e-6, "µm"),), ((1e-9, "nm"),)
SHORT = ((1e-6, "µm"), (1e-9, "nm"))
WATT, JOULE, EV, RADIAN = ladder("W", 12, -18), ladder("J", 0, -18), ladder("eV", 9, -3), ladder("rad", 0, -9)


def recorded(x):
    """A value of the record at its five significant digits: in plain decimal from 0.001
    to 99999, and as a power of ten outside that range. A value that is not finite is
    written as the record writes it."""
    if not math.isfinite(x):
        return repr(float(x))
    if x == 0:
        return "0"
    if 1e-3 <= abs(x) < 1e5:
        return sig(x, 5)
    mant, expo = f"{x:.4e}".split("e")
    return f"${mant}\\times10^{{{int(expo)}}}$"


def text_row(label, text):
    return {"label": label, "text": text, "values": (), "units": (), "unit": "", "mark": ""}


def number_row(label, values, units=(), unit="", form=None, join=", ", mark="", lead=""):
    """A row of numbers. units is a ladder of (factor, name) pairs, largest first, from which
    case_rows_over() takes one unit for the row over every input file shown, or it is empty
    and unit names the unit as it stands. Equal values of a range are written once. lead
    is written before the numbers, as the count of "12 x 3.99"."""
    values = tuple(values)
    if join == " to " and len(values) == 2 and values[0] == values[1]:
        values = values[:1]
    return {"label": label, "text": None, "values": values, "units": tuple(units), "unit": unit,
            "form": form or sig, "join": join, "mark": mark, "lead": lead}


def row_key(rows):
    """What two input files must share for a group to be shown once."""
    return [(r["label"], r["text"], r["values"], r["mark"], r.get("lead", "")) for r in rows]


def case_rows_over(rows_of, over):
    """The rows of one group as (quantity, [cell for each input file of over], unit). The
    unit of a row is one for all of its cells: the largest of its ladder in which the
    largest value of the row is 1 or more, and the unit without a prefix where that value
    is under the smallest of the ladder or is zero, or where the values of the row are more
    than six decades apart. The numbers of a cell with a negative
    one are set as mathematics, so that the sign is a minus sign."""
    def cell(r, factor):
        if r is None:
            return ""
        if r["text"] is not None:
            return r["text"]
        parts = [r["form"](x / factor) for x in r["values"]]
        if any(s.startswith("-") for s in parts):
            parts = [s if s.startswith("$") else f"${s}$" for s in parts]
        return r["lead"] + r["join"].join(parts) + r["mark"]

    by = {n: {r["label"]: r for r in rows_of[n]} for n in over}
    out = []
    for label in dict.fromkeys(r["label"] for n in over for r in rows_of[n]):
        rows = [by[n].get(label) for n in over]
        first = next(r for r in rows if r)
        factor, unit = 1.0, first["unit"]
        if first["units"]:
            finite = [abs(x) for r in rows if r for x in r["values"] if math.isfinite(x)]
            big = max(finite, default=0.0)
            base = next(((f, u) for f, u in first["units"] if f == 1.0), first["units"][-1])
            factor, unit = next(((f, u) for f, u in first["units"] if big >= f), base)
            # Cells more than six decades apart share no prefix, and take the unit without one.
            small = min((x for x in finite if x != 0), default=big)
            if small > 0 and big / small > 1e6:
                factor, unit = base
        out.append((label, [cell(r, factor) for r in rows], unit))
    return out


def case_groups(q, lattice, anchors=None):
    """The case of one input file in the groups of the program's printout, lattice, window,
    beam, field and derived, as {group: [row, ...]}, from its rows q of the record,
    {quantity: (value, unit)}, and the lattice file it names. A row is text_row()'s or
    number_row()'s. A value that setup derived carries the printout's mark, an asterisk.
    anchors gives the label of each file that the page shows, and the lattice file is a
    link to its text where the page shows it."""
    def v(name):
        return float(q[name][0]) if name in q else None

    def has(*names):
        return all(n in q for n in names)

    def spread(name):
        return (v(name + "_min") if has(name + "_min") else v(name), v(name))

    def star(name):
        return " \\*" if q.get(name + "_derived", ("no",))[0] == "yes" else ""

    lat = []
    if lattice:
        shown = (anchors or {}).get(lattice)
        lat.append(text_row("file", f"[`{lattice}`](#{shown})" if shown else f"`{lattice}`"))
    if has("line_length"):
        lat.append(number_row("length", (v("line_length"),), METRE))
        if has("tracked_length") and v("tracked_length") < v("line_length") * (1 - 1e-6):
            lat.append(number_row("tracked to", (v("tracked_length"),), METRE))
    if has("n_undulator"):
        n, hel = int(v("n_undulator")), int(v("n_undulator_helical"))
        lat += [text_row("undulator", "helical" if hel == n else "planar" if hel == 0 else f"{hel} helical, {n - hel} planar"),
                number_row("period", spread("undulator_period"), MILLI, join=" to "),
                number_row("undulator parameter", spread("undulator_aw"), form=lambda x: f"{x:.4f}", join=" to "),
                number_row("segments", spread("undulator_length"), METRE, join=" to ", lead=f"{n} × ")]
    if has("n_quadrupole"):
        lat += [text_row("quadrupoles", f"{int(v('n_quadrupole'))}"),
                number_row("quadrupole strength", (v("quadrupole_k1_min"), v("quadrupole_k1_max")), unit="$\\mathrm{m}^{-2}$",
                           form=lambda x: f"{x:.3g}", join=" to ")]
    if has("n_bend"):
        lat += [text_row("bends", f"{int(v('n_bend'))}"),
                # The five digits of the record, which tell apart two angles that set the phase
                # of the light at the next segment, as on the two runs of chicane.
                number_row("largest bend angle", (v("bend_angle_max"),), RADIAN, form=lambda x: sig(x, 5))]

    win = []
    if has("n_slice", "slice_spacing", "wavelength"):
        n, per = int(v("n_slice")), v("slice_spacing") / v("wavelength")
        # The record holds five significant digits of the spacing and of the wavelength.
        per = f"{round(per)}" if abs(per - round(per)) < 1e-3 * per else sig(per)
        win = [text_row("slices", f"{n}" if n > 1 else "1, steady state"), text_row("wavelengths / slice", per),
               number_row("length", (n * v("slice_spacing"),), SHORT)]

    beam = []
    if has("reference_energy"):
        beam += [number_row("reference energy", (v("reference_energy"),), ((1e9, "GeV"), (1e6, "MeV"))),
                 number_row("Lorentz factor", (v("gamma0"),), form=lambda x: sig(x, 5))]
    if has("current"):
        label = "current" if not has("bunch_charge") else "current, uniform" if q["current_uniform"][0] == "yes" else "current, peak"
        beam.append(number_row(label, (v("current"),), ((1e3, "kA"), (1.0, "A"))))
    if has("bunch_charge"):
        beam.append(number_row("charge", (v("bunch_charge"),), ((1e-9, "nC"), (1e-12, "pC"), (1e-15, "fC"))))
    if has("bunch_length_rms"):
        beam.append(number_row("bunch length", (v("bunch_length_rms"),), SHORT))
    if has("norm_emit_x", "norm_emit_y"):
        beam.append(number_row("emittance x, y", (v("norm_emit_x"), v("norm_emit_y")), MICRO))
    if has("initial_sigma_pz"):
        beam.append(text_row("momentum spread", power_of_ten(v("initial_sigma_pz")) if v("initial_sigma_pz") > 0 else "0"))
    if has("initial_sigma_x", "initial_sigma_y"):
        beam.append(number_row("size x, y", (v("initial_sigma_x"), v("initial_sigma_y")), MICRO))
    if has("initial_beta_x", "initial_beta_y"):
        beam.append(number_row("beta x, y", (v("initial_beta_x"), v("initial_beta_y")), METRE))
    if has("initial_alpha_x", "initial_alpha_y"):
        beam.append(number_row("alpha x, y", (v("initial_alpha_x"), v("initial_alpha_y")), form=lambda x: f"{x:.2f}"))
    if has("n_particle"):
        beam.append(text_row("macroparticles / slice", q["n_particle"][0] + star("n_particle")))
    if has("beamlet_size"):
        beam.append(text_row("beamlet size", q["beamlet_size"][0] + star("beamlet_size")))

    field = []
    if has("wavelength"):
        field += [number_row("wavelength", (v("wavelength"),), NANO),
                  number_row("photon energy", (v("photon_energy"),), ((1e3, "keV"), (1.0, "eV")))]
    if has("grid_n_pts"):
        field.append(text_row("grid points", q["grid_n_pts"][0] + star("grid")))
    if has("grid_half_width"):
        field.append(number_row("grid half width", (v("grid_half_width"),), ((1e-3, "mm"), (1e-6, "µm")),
                                mark=star("grid")))
    if has("grid_cell"):
        field.append(number_row("grid cell", (v("grid_cell"),), MICRO, mark=star("grid")))

    derived = []
    if has("rho_1d"):
        derived = [text_row("FEL parameter", power_of_ten(v("rho_1d"))),
                   number_row("gain length", (v("gain_length_1d"),), METRE)]
    groups = {"lattice": lat, "window": win, "beam": beam, "field": field, "derived": derived}
    return {name: rows for name, rows in groups.items() if rows}


# The label under which the exit power of any one field component is defined.
COMPONENT = "at the exit, one component"

# The definition of each label of a card, by its group. definitions() writes them on the
# page that lists the examples, and a label of a card links to its definition there.
DEFINE = {
    "lattice": {
        "file": "The lattice file that the input file names. The link shows its text.",
        "length": "The length of the line, the $s$ of its end.",
        "tracked to": "The $s$ of the last record, where the run stops before the end of the line.",
        "undulator": "The type of the FEL elements, helical or planar.",
        "period": "The period of the undulator.",
        "undulator parameter": "The rms undulator parameter $a_w$, which for a planar undulator is $K/\\sqrt{2}$."
                               " A range is that of a tapered line.",
        "segments": "The number of FEL elements and the length of each.",
        "quadrupoles": "The number of quadrupoles of the line.",
        "quadrupole strength": "The range of the quadrupole strength $k_1$ over the line.",
        "bends": "The number of bends of the line, the elements with a bend angle.",
        "largest bend angle": "The largest magnitude of the bend angle of a bend of the line.",
    },
    "window": {
        "slices": "The number of slices of the window. A steady-state run has one.",
        "wavelengths / slice": "The spacing of the slices in radiation wavelengths, the key `window.n_wavelength`.",
        "length": "The length of the window, the number of slices times their spacing.",
    },
    "beam": {
        "reference energy": "The reference energy of the line, the parameter `e_tot` of the lattice, around "
                            "which the beam is loaded.",
        "Lorentz factor": "The Lorentz factor of the reference energy, $\\gamma = E/mc^2$, which the printout "
                          "states as `gamma0`.",
        "current": "The current of the one slice of a steady-state run.",
        "current, uniform": "The mean of the slice currents at the first record, which differ by no more than a tenth of it.",
        "current, peak": "The largest slice current at the first record.",
        "charge": "The charge of the window at the first record.",
        "bunch length": "The rms length of the current profile over the window.",
        "emittance x, y": "The normalized rms emittance in each plane at the entrance, from the second moments of "
                          "the slices at the first record, averaged over the slices by their current.",
        "momentum spread": "The rms relative momentum spread of a slice at the entrance, averaged over the slices by "
                           "their current.",
        "size x, y": "The rms beam size in each plane at the entrance.",
        "beta x, y": "The beta function of the beam in each plane at the entrance, its second moment over its "
                     "geometric emittance.",
        "alpha x, y": "The alpha function of the beam in each plane at the entrance.",
        "macroparticles / slice": "The macroparticles of the fullest slice at the first record. In the sample mode it is the "
                                  "key `beam.n_particle`, and in the keep mode that key is the number of particles "
                                  "of the whole bunch.",
        "beamlet size": "The macroparticles of a beamlet, the key `beam.beamlet_size`.",
    },
    "field": {
        "wavelength": "The radiation wavelength of the fundamental, the key `field.lambda0`.",
        "photon energy": "The energy of a photon of that wavelength, $hc/\\lambda$, as the printout states it.",
        "grid half width": "The distance from the axis to the edge of the transverse grid in either plane, the key "
                           "`field.grid_half_width`.",
        "grid points": "The points of the transverse grid along one side, the key `field.grid_n_pts`.",
        "grid cell": "The spacing of the transverse grid.",
    },
    "derived": {
        "FEL parameter": "The FEL parameter $\\rho$ of the one-dimensional theory, which setup derives from the beam and "
                         "the undulator.",
        "gain length": "The power gain length of the one-dimensional theory, $\\lambda_u/(4\\pi\\sqrt{3}\\rho)$ for the undulator period $\\lambda_u$.",
    },
    "pulse energy": {
        "at the exit": "The energy of the whole pulse at the last record: that of the window and that of the light "
                       "that slippage carried out of it.",
        "in the window, at the exit": "The energy of the field in the window at the last record.",
        "largest": "The largest pulse energy along the line.",
        "largest at s": "The position of the first record within 1e-12 of the largest pulse energy.",
        "after the first element": "The pulse energy at the end of the first element.",
        "e-folding length": "The e-folding length of the pulse energy over the five records of the gain length of the "
                            "mode. The two lengths agree where the window holds the slippage and the power is in the "
                            "mode. The e-folding length is the longer where light leaves the window, since the light "
                            "that has left is no longer amplified, and it differs from the gain length where the "
                            "wide-angle emission is a large part of the pulse energy.",
    },
    "power": {
        "at the exit": "The radiation power of the window at the last record, summed over the slices.",
        "at the exit / slice": "The power at the last record divided by the number of slices.",
        "largest slice at the exit": "The power of the slice with the most power at the last record.",
        "spread over slices at the exit": "The rms of the slice powers at the last record over their mean.",
        "largest": "The largest power of the window along the line.",
        "largest at s": "The position of the first record within 1e-12 of the largest power.",
        "after the first element": "The power of the window at the end of the first element.",
        "after the first element / slice": "The power at the end of the first element divided by the number of slices.",
        COMPONENT: "The exit power of one field component beyond the total: a second polarization, as `y`, or a "
                   "harmonic, as `harm3`. The row names the component.",
    },
    "bunching": {
        "at the start": "The mean over the slices of the magnitude of the bunching at the first record.",
        "at the exit": "The mean over the slices of the magnitude of the bunching at the last record.",
        "largest slice at the exit": "The largest magnitude of the bunching of a slice at the last record.",
        "largest": "The largest value along the line of the mean bunching of the slices.",
        "largest at s": "The position of that record, the saturation point.",
        "slice power there": "The power of the slice with the most power at the record of the largest bunching.",
    },
    "mode and wide angle": {
        "split angle": "The angle at which the power is divided into the mode and the wide-angle emission.",
        "mode peak": "The largest power inside the split angle along the line.",
        "mode peak at s": "The position of the first record within 1e-12 of the mode peak.",
        "bunching at the mode peak": "The mean bunching of the slices at the record of the mode peak.",
        "gain length": "The shortest e-folding length of the power inside the split angle over five consecutive "
                       "records, the exponential regime.",
        "exit power inside": "The power inside the split angle at the last record that has the split.",
        "exit power outside": "The power outside the split angle at the last record that has the split.",
        "last split at s": "The position of the last record that has the split, where it is not the last record.",
        "outside / inside, mode peak": "The ratio of the power outside the split angle to the power inside it at "
                                       "the record of the mode peak.",
        "outside / inside, exit": "The ratio of the power outside the split angle to the power inside it at the exit.",
    },
    "beam energy": {
        "mean, start": "The mean of the slice energies at the first record.",
        "mean, exit": "The mean of the slice energies at the last record.",
        "mean, exit minus start": "The mean of the slice energies at the last record less that at the first.",
        "slice spread, start": "The mean over the slices of the rms energy spread of a slice at the first record.",
        "slice spread, exit": "The mean over the slices of the rms energy spread of a slice at the last record.",
        "span over slices, exit": "The largest slice energy less the smallest at the last record, head to tail.",
    },
    "run": {
        "records": "The records of the statistics file along the line.",
        "FEL steps": "The integration steps of the FEL elements.",
        "grid rounded up from": "The grid points that setup derived, before it rounded them up.",
        "filter mode angle": "The mode angle of the source filter, as setup printed it.",
        "filter rho angle": "The rho angle of the source filter, as setup printed it.",
        "filter angle ratio": "The ratio of the mode angle of the source filter to its rho angle.",
        "filter edge": "The angle of the edge of the source filter.",
    },
}

# The measured quantities of the record in their groups: the label of a row, its quantity
# and the ladder of its unit, or nothing for a number without a unit. A count is written
# as it is recorded.
RESULT = (
    ("pulse energy", (("at the exit", "exit_pulse_energy", JOULE),
                      ("in the window, at the exit", "exit_window_energy", JOULE),
                      ("largest", "peak_pulse_energy", JOULE), ("largest at s", "peak_pulse_energy_s", METRE),
                      ("after the first element", "pulse_energy_after_first_element", JOULE),
                      ("e-folding length", "pulse_efold_length", METRE))),
    ("power", (("at the exit", "exit_power", WATT), ("at the exit / slice", "exit_power_per_slice", WATT),
               ("largest slice at the exit", "exit_power_slice_max", WATT),
               ("spread over slices at the exit", "exit_power_slice_spread", ()),
               ("largest", "peak_power", WATT), ("largest at s", "peak_power_s", METRE),
               ("after the first element", "power_after_first_element", WATT),
               ("after the first element / slice", "power_after_first_element_per_slice", WATT))),
    ("bunching", (("at the start", "initial_bunching", ()), ("at the exit", "exit_bunching", ()),
                  ("largest slice at the exit", "exit_bunching_max", ()), ("largest", "bunching_max", ()),
                  ("largest at s", "bunching_max_s", METRE),
                  ("slice power there", "slice_power_max_at_bunching_max", WATT))),
    ("mode and wide angle", (("split angle", "split_angle", RADIAN), ("mode peak", "mode_peak_inside", WATT),
                             ("mode peak at s", "mode_peak_s", METRE),
                             ("bunching at the mode peak", "bunching_peak", ()),
                             ("gain length", "gain_length", METRE),
                             ("exit power inside", "exit_power_inside", WATT),
                             ("exit power outside", "exit_power_outside", WATT),
                             ("last split at s", "exit_power_inside_s", METRE),
                             ("outside / inside, mode peak", "wide_angle_ratio", ()),
                             ("outside / inside, exit", "wide_angle_ratio_exit", ()))),
    ("beam energy", (("mean, start", "initial_energy", EV), ("mean, exit", "exit_energy", EV), ("mean, exit minus start", "energy_change", EV),
                     ("slice spread, start", "initial_sigma_energy", EV),
                     ("slice spread, exit", "exit_sigma_energy", EV),
                     ("span over slices, exit", "exit_energy_span", EV))),
    ("run", (("records", "n_record", None), ("FEL steps", "fel_steps", None),
             ("grid rounded up from", "grid_derived_from", None),
             ("filter mode angle", "filter_mode_angle", RADIAN), ("filter rho angle", "filter_rho_angle", RADIAN),
             ("filter angle ratio", "filter_ratio", ()), ("filter edge", "filter_edge", RADIAN))),
)
# The quantities of the record that the cards of the case show and no card of RESULT does.
IN_CASE = CASE + ("n_slice", "slice_spacing", "n_particle", "n_particle_derived", "grid_n_pts",
                  "grid_cell", "grid_derived", "beamlet_size", "beamlet_size_derived")


def result_groups(q, where):
    """The measured quantities of one input file in the groups of RESULT, as case_groups()
    gives the case, from its rows q of the record. The exit power of a field component
    beyond the total, a second polarization or a harmonic, is a row of the group power.
    A quantity of the record that no card shows is an error and not an omission."""
    groups, used = {}, set()
    for group, spec in RESULT:
        rows = []
        for label, name, units in spec:
            if name not in q:
                continue
            used.add(name)
            if units is None:
                rows.append(text_row(label, q[name][0]))
            else:
                rows.append(number_row(label, (float(q[name][0]),), units, form=recorded))
        if group == "power":
            for name in sorted(n for n in q if n.startswith("exit_power_") and n not in used
                               and not any(n == s[1] for _, sp in RESULT for s in sp)):
                used.add(name)
                rows.append(number_row(f"at the exit, {name[len('exit_power_'):]}", (float(q[name][0]),), WATT, form=recorded))
        if rows:
            groups[group] = rows
    left = sorted(set(q) - used - set(IN_CASE))
    if left:
        raise SystemExit(f"{where}: the record holds {', '.join(left)}, which no card of the page shows. "
                         "Give each a row in RESULT or in case_groups().")
    return groups


# The printouts of the runs, which examples/run_examples.sh cuts from their logs, in a
# directory of the committed pages: <dir>/<input file without .toml>.txt. They are read
# from there whatever --out names, so that pages written elsewhere, as the validation suite
# writes them, are the committed ones.
PRINTOUT = Path("docs") / "generated" / "examples" / "printout"


def printout_section(page, d, root):
    """The printout of each run of the example d at the end of its page, from the text that
    the runner wrote under root. An example that the runner does not run has none."""
    files = sorted((root / d.name).glob("*.txt"), key=lambda f: (f.stem != "lucifer", f.stem)) \
        if (root / d.name).is_dir() else []
    if not files:
        return
    page += ["## The printout", "",
             ("The printout of " + (f"`{files[0].stem}.toml`" if len(files) == 1 else "each input file")
              + ", the header with its settings and its derived quantities and the result, as the program writes it "
              "to the terminal. The version, the day, the machine, the estimate of the time and the progress of the "
              "run are left out, since they change from one run to the next. The runner writes it from the log of "
              "the run, and the keystone regenerates this page from it."), ""]
    for f in files:
        if len(files) > 1:
            page += [f"### The printout of `{f.stem}.toml`", ""]
        page += ["```text", f.read_text().rstrip("\n"), "```", ""]


def lattice_of(path):
    """The lattice file an input file names, from the directory above examples/."""
    m = re.search(r'^lattice\s*=\s*"([^"]+)"', path.read_text(), re.M)
    if not m:
        return ""
    parts = []
    for part in (path.parent.name, *m.group(1).split("/")):
        parts = parts[:-1] if part == ".." else parts + [part]
    return "/".join(["examples", *parts])


def out_root_of(path):
    m = re.search(r'^out_root\s*=\s*"([^"]+)"', path.read_text(), re.M)
    return m.group(1) if m else ""


def definition_label(group, label):
    """The label of the definition of a row, on the page that lists the examples."""
    def slug(name):
        return re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")
    return f"q-{slug(group)}-{slug(label)}"


def defined(group, label, where):
    """The label of a row as a link to its definition, which definitions() writes on the
    page that lists the examples. The site shows the definition when the pointer rests on
    the link. The exit power of a field component links the one definition of a component."""
    name = COMPONENT if group == "power" and label.startswith("at the exit, ") else label
    if name not in DEFINE.get(group, {}):
        raise SystemExit(f"{where}: the row {label} of the group {group} has no definition in DEFINE")
    return f"[{label}]({INDEX_PAGE}#{definition_label(group, name)})"


def definitions():
    """The section of the page that lists the examples in which every label of a card is
    defined, group by group, from DEFINE. A definition is a paragraph that opens with its
    label in bold, as an entry of the glossary does, under a label of its own."""
    out = ["(ex-quantities)=", "## The quantities of an example page", "",
           "Each example page states its lattice and its beam, and what its run measured, in cards. A label of a "
           "card is defined here, under the name of its card. The first five cards are those of the section "
           "\"The lattice and the beam\", in the groups of the header that the program prints, and the others are "
           "those of the section \"Measurements\". Every quantity is read or computed from the "
           "statistics file of the run by `tests/scripts/example_record.py`.", ""]
    for group, entries in DEFINE.items():
        out += [f"### {group}", ""]
        for label, text in entries.items():
            out += [f"({definition_label(group, label)})=", f"**{label}.** {text}", ""]
    return out


def cards(page, cols, names, where):
    """A card for each group of cols, {input file: {group: rows}}, two to a row as in the
    program's printout. A row is the quantity, its value and its unit, each in a column of
    its own. A group in which the input files agree is shown once, with no header row,
    and a group in which they differ has a column for each, named in its header. Returns
    whether every group is shown once."""
    groups = list(dict.fromkeys(g for n in names for g in cols[n]))
    shown = {g: names[:1] if all(row_key(cols[n].get(g, [])) == row_key(cols[names[0]].get(g, [])) for n in names)
             else names for g in groups}
    same = all(len(shown[g]) == 1 for g in groups)
    page += [f":::::{{grid}} {'1 1 2 2' if same else '1 1 1 1'}", ""]
    for group in groups:
        over = shown[group]
        page += [f"::::{{card}} {group}", "", ":::{list-table}"]
        if len(over) > 1:
            page += [":header-rows: 1", "", "* -", *(f"  - `{n}`" for n in over), "  -"]
        else:
            page.append("")
        for label, cells, unit in case_rows_over({n: cols[n].get(group, []) for n in over}, over):
            page += [f"* - {defined(group, label, where)}", *(f"  - {c}" if c else "  -" for c in cells),
                     f"  - {unit}" if unit else "  -"]
        page += [":::", "::::", ""]
    page += [":::::", ""]
    return same


def shared_note(names, same):
    return "" if len(names) == 1 else " The input files of the example do not differ in these quantities." if same \
        else " A group in which the input files do not differ is shown once."


def case_section(page, d, inputs, figure, anchors):
    """The section of the case of one example: the figure of its line, where the runner
    drew one, and the lattice and the beam in the groups of the program's printout, a card
    for each group."""
    names = sorted(inputs, key=lambda n: (n != "lucifer.toml", n))
    cols = {n: case_groups(inputs[n], lattice_of(d / n), anchors) for n in names}
    if not any(cols.values()):
        return
    page += ["## The lattice and the beam", ""]
    if figure:
        q = inputs[names[0]]
        line, tracked = float(q["line_length"][0]), float(q.get("tracked_length", q["line_length"])[0])
        over = (f"the {scaled(line, METRE)} of the line" if tracked >= line * (1 - 1e-6)
                else f"the first {scaled(tracked, METRE)} of the line, which is {scaled(line, METRE)} long")
        und, quad = int(float(q.get("n_undulator", ("0",))[0])), int(float(q.get("n_quadrupole", ("0",))[0]))
        bend = int(float(q.get("n_bend", ("0",))[0]))
        parts = [f"{und} undulator segment{'s' if und != 1 else ''}"] \
            + ([f"{quad} quadrupole{'s' if quad != 1 else ''}"] if quad else []) \
            + ([f"{bend} bend{'s' if bend != 1 else ''}"] if bend else [])
        drawn = parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]
        kinds = ["each undulator segment is an orange box at its rms undulator parameter $a_w$"] \
            + (["each quadrupole a blue box at its strength $k_1$"] if quad else []) \
            + (["each bend a crimson box above the axis for a positive bend angle and below it for a negative one, "
                "its height in proportion to its angle"] if bend else [])
        boxes = kinds[0] if len(kinds) == 1 else ", ".join(kinds[:-1]) + ", and " + kinds[-1]
        page += [f":::{{figure}} {d.name}-lattice.svg", f":label: fig-lattice-{d.name.replace('_', '-')}",
                 f":alt: The beta functions of the beam in x and in y as functions of s over {over}, "
                 f"above the layout of the lattice with {drawn}.", "",
                 f"The beta functions of the beam of `{names[0]}` as functions of $s$, above the layout of the lattice: "
                 f"{boxes}. The beta functions are those of the tracked beam, from its second moments "
                 "at every record, and are not computed from the lattice. "
                 f"`python -m lucifer.plot lattice {out_root_of(d / names[0])}.stats.h5` draws the figure.", ":::", ""]
    intro = len(page)
    same = cards(page, cols, names, d)
    page[intro:intro] = [
        "The lattice and the beam of " + ("this run" if len(names) == 1 else "these runs")
        + ", from the statistics file" + ("" if len(names) == 1 else " of each")
        + ", in the groups of the header that the program prints. The quantities of the beam are those at the "
        "entrance of the line. They are moments of the macroparticles that were loaded, so they differ from the values "
        "of the input file by the statistics of the load. A value marked \\* was derived by the program and is not "
        f"stated in the input file. A label links to its definition in [the list of the quantities]({INDEX_PAGE}#ex-quantities), "
        "which the site also shows when the pointer rests on the label."
        + shared_note(names, same), ""]


def result_section(page, d, inputs, figure):
    """The section of what the runs of one example measured: the figure of the pulse energy
    of its first input file, where the runner drew one, with the values that it marks, and
    the cards of RESULT."""
    names = sorted(inputs, key=lambda n: (n != "lucifer.toml", n))
    cols = {n: result_groups(inputs[n], f"{d.name}/{n}") for n in names}
    page += ["## Measurements", ""]
    q = inputs[names[0]]
    if figure and float(q.get("exit_pulse_energy", ("0",))[0]) > 0:
        def val(name, units):
            return scaled(float(q[name][0]), units)
        marks = []
        if float(q.get("pulse_energy_after_first_element", ("0",))[0]) > 0:
            marks.append(f"{val('pulse_energy_after_first_element', JOULE)} at the end of the first element")
        if float(q["peak_pulse_energy"][0]) > float(q["exit_pulse_energy"][0]) * (1 + 1e-6):
            marks.append(f"{val('peak_pulse_energy', JOULE)} at its maximum, at {val('peak_pulse_energy_s', METRE)}")
        marks.append(f"{val('exit_pulse_energy', JOULE)} at the exit")
        fit = (f" The broken line is its exponential fit over the five records of the gain length, with an "
               f"e-folding length of {val('pulse_efold_length', METRE)}." if "pulse_efold_length" in q else "")
        page += [f":::{{figure}} {d.name}-growth.svg", f":label: fig-growth-{d.name.replace('_', '-')}",
                 f":alt: The pulse energy on a logarithmic axis as a function of s over the "
                 f"{val('tracked_length', METRE)} tracked, above the layout of the lattice, with "
                 f"{plain(' and '.join(marks))} marked.", "",
                 f"The pulse energy of `{names[0]}` as a function of $s$ on a logarithmic axis, above the layout of "
                 "the lattice, with the energy of the window where the two differ. The marks are values of the card "
                 f"`pulse energy`: {', '.join(marks)}.{fit} The dotted line stands at the largest mean bunching of the "
                 f"slices, at {val('bunching_max_s', METRE)}. "
                 f"`python -m lucifer.plot growth {out_root_of(d / names[0])}.stats.h5` draws the figure.", ":::", ""]
    intro = len(page)
    same = cards(page, cols, names, d)
    page[intro:intro] = [
        "What " + ("this run" if len(names) == 1 else "each of these runs") + " measured, from "
        + ("its" if len(names) == 1 else "its own") + " statistics file. A value has the five significant digits of "
        "the record, `examples/measured.tsv`, which the keystone regenerates, and the unit of a row carries its SI "
        f"prefix. A label links to its definition in [the list of the quantities]({INDEX_PAGE}#ex-quantities), "
        "which the site also shows when the pointer rests on the label." + shared_note(names, same), ""]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--examples", required=True, help="The examples directory")
    p.add_argument("--out", required=True, help="Directory to write the pages into")
    p.add_argument("--downloads", help="Also write the archives of the examples into this directory, "
                                       "docs/downloads, which the pages offer for download")
    p.add_argument("--printouts", help="The printouts of the runs, by default "
                                       "docs/generated/examples/printout beside the examples directory")
    args = p.parse_args()

    ex = Path(args.examples)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    printouts = Path(args.printouts) if args.printouts else ex.resolve().parent / PRINTOUT

    dirs = sorted(d for d in ex.iterdir() if d.is_dir() and (d / "README.md").is_file())
    names = {d.name for d in dirs}
    if not dirs:
        raise SystemExit(f"{ex}: no example directory carries a README.md")

    written = []
    record = read_record(ex / "measured.tsv")

    # The index page, from the examples index, plus the lattice every example shares.
    idx = ex / "README.md"
    title, body = split_title(idx.read_text(), idx)
    page = front_matter(title, "All examples", f"examples/{idx.name}", "reference")
    # The archive of every example, for a reader with no clone of the repository, and the
    # figure of the Aramis line under the opening paragraph of the section that states it.
    page += [f"All the examples are in {{download}}`{ARCHIVE_ALL} <{DOWNLOADS}/{ARCHIVE_ALL}>`, which unpacks to the "
             f"directory `{ARCHIVE_ROOT}`. The page of each example also offers the files of that example alone, in an "
             "archive and one by one.", ""]
    aramis = [":::{figure} sase-lattice.svg", ":label: fig-aramis-line",
              ":alt: The beta functions of the beam in x and in y as functions of s over the 57 m of the Aramis line, "
              "alternating with the period of the FODO cell, above the layout of the line with 12 undulator segments "
              "and 12 quadrupoles of alternating sign.", "",
              "The Aramis line: the beta functions of the beam of the example `sase` as functions of $s$, above the "
              "layout of the line. Each undulator segment is an orange box at its rms undulator parameter $a_w$, and each "
              "quadrupole a blue box at its strength $k_1$. The beam is matched to the cell, so that its beta functions "
              "alternate with the period of the cell, 9.5 m. They are those of the tracked beam and are not computed "
              "from the lattice. `python -m lucifer.plot lattice sase.stats.h5` draws the figure.", ":::", ""]
    text = label_sections(rewrite_links(body, names, idx)).rstrip("\n")
    head = re.search(r"^## The Aramis line\n\n[^\n]+\n\n", text, re.M)
    if head is None:
        raise SystemExit(f"{idx}: no section \"The Aramis line\" with an opening paragraph, so the figure of the "
                         "line has no place")
    text = text[:head.end()] + "\n".join(aramis) + "\n" + text[head.end():]
    page += [text, "",
            "## Where the numbers come from", "",
            "On the page of an example that the runner `examples/run_examples.sh` runs, the section "
            "\"Measurements\" is written from `examples/measured.tsv`, which the runner writes from the stats "
            "file and the log of each run it makes. The README of such an example ends with a link to its "
            "page. An example that is run by hand has no rows in the file, and its README states its "
            "measurements itself. The keystone regenerates that file and these pages and "
            "requires no diff, so a number on a page is the number the current binary gives. The section "
            "\"The lattice and the beam\" of each page is written from the same file, and its figure by "
            "`lucifer.plot.lattice` from the statistics file of the run.", "",
            *definitions(),
            "## The shared lattice", "",
            "Most examples call this line. The ones that need a different lattice carry "
            "their own, shown on their own page.", ""]
    embed(page, ex / "aramis.bmad", download=f"{FROM_PAGE}/aramis.bmad")
    (out / INDEX_PAGE).write_text("\n".join(page).rstrip("\n") + "\n")
    written.append((INDEX_PAGE[:-3], 1))

    for d in dirs:
        readme = d / "README.md"
        title, body = split_title(readme.read_text(), readme)
        files = gather(d)
        if not files:
            raise SystemExit(f"{d}: no input file to embed")

        page = front_matter(title, d.name, f"examples/{d.name}/", "how-to, record")
        # The figure the runner saved, referenced beside the page it belongs to.
        if d.name not in NO_FIGURE:
            page += [f"![{d.name}]({d.name}.svg)", ""]
        # Where the files of the example are, for a reader of this page with no clone of the
        # repository, and where its commands run.
        page += [f"The files of this example, with every lattice that they name, are in "
                 f"{{download}}`{d.name}.zip <{DOWNLOADS}/{d.name}.zip>`, and all the examples are in "
                 f"{{download}}`{ARCHIVE_ALL} <{DOWNLOADS}/{ARCHIVE_ALL}>`. Either unpacks to the directory "
                 f"`{ARCHIVE_ROOT}`, and the commands of this page run in `{ARCHIVE_ROOT}/{d.name}`, which in a clone "
                 f"of the repository is `examples/{d.name}`. `lucifer` is the program "
                 "([the installation guide](../../install.md)).", ""]
        body = strip_page_link(body, d.name, readme, d.name in record)
        page += [rewrite_links(body, names, readme).rstrip("\n"), ""]
        # Every lattice file the page shows, by the path the case names it with, from the
        # directory above examples/.
        shared = shared_lattices(d, files)
        own = [f for f in files if f.suffix in (".bmad", ".lat")]
        named = {f: f"examples/{d.name}/{f.name}" for f in own}
        named.update({f: "examples/" + f.relative_to(ex.resolve()).as_posix() for f in shared})
        anchors = {name: file_anchor(d, f) for f, name in named.items()}
        if len(set(anchors.values())) != len(anchors):
            raise SystemExit(f"{d}: two lattice files of the page share a name, so their labels would collide")
        if d.name in record:
            case_section(page, d, record[d.name], d.name not in NO_FIGURE, anchors)
            result_section(page, d, record[d.name], d.name not in NO_FIGURE)
        page += ["## The input files", "",
                 "The input file, its variants, and any lattice they name, as they are on disk."
                 + (" A lattice outside this directory that an input file names or that a lattice here calls "
                    "is shown after them." if shared else ""), ""]
        for f in files:
            embed(page, f, anchor=anchors.get(named.get(f)), download=f"{FROM_PAGE}/{d.name}/{f.name}")
        for f in shared:
            embed(page, f, label=named[f], anchor=anchors[named[f]],
                  download=f"{FROM_PAGE}/" + f.relative_to(ex.resolve()).as_posix())
        printout_section(page, d, printouts)
        (out / f"{d.name}.md").write_text("\n".join(page).rstrip("\n") + "\n")
        written.append((d.name, len(files)))

    if args.downloads:
        n = write_downloads(ex, dirs, Path(args.downloads))
        print(f"wrote {n} archives to {args.downloads}")
    print(f"wrote {len(written)} pages to {out}")
    for name, n in written:
        print(f"  {name:20s} {n} file(s) embedded")
    return 0


if __name__ == "__main__":
    sys.exit(main())
