#!/usr/bin/env python3
"""
Check that an explanation names no configuration and no facility as the source of a number.

  check_explanations.py [--root <repository root>] [--list]

An explanation holds what follows from the method, from the source code or from the
published literature, and a number that was measured on a configuration or at a facility
stands in a record. This check applies two criteria to the names. The pages and their
kinds are those of check_page_kinds.py. A page tagged explanation is read whole. A page
tagged explanation and record is read above the heading Measurements, at which its record
begins. A part of a generated page that a page includes is read where it is included.

  Criterion 1. The name of a configuration, written as a code string, stands only inside a
  prf:example block. A configuration is an example, a tier or a section of the validation
  suite, or a case distributed with Genesis4. The examples are the directories of examples/. The
  tiers are TIERS of tests/run_fel_validation.sh and the names of TOLERANCE in
  compare_fel.py, and the sections are SECTION_ORDER of the same shell script. A path that
  holds examples/<name> names that example.

  Criterion 2. The name of a facility or of an FEL line stands only inside a prf:example
  block or in a sentence that holds a link to a label of docs/references.md. A code string
  is not read for it, so that flash1 is the example and FLASH1 the facility.

A worked example, the prf:example block, evaluates a formula of its page and may name what
supplies the parameters, so both criteria admit it.

Some names of configurations are also words of the input: a table, a key, or a value of a
key or of an attribute. One is unaveraged, an example and a value of fel_method. Such a
name is judged where it stands, by the first of these rules that applies.

  Next to the word example, tier, section or check it is the configuration.
  Next to the word table, key, value, attribute, row, column or part it is the word of the
  input. The header that the program prints names its rows after the keys.
  In a paragraph that also holds, as a code string, the key or the attribute that takes the
  value, or a key of the table, or the full name of the key, it is the word of the input.
  Elsewhere it is the configuration.

EXCEPTIONS lists the passages that are admitted for a stated reason, each by its page and a
label of that page. The passage is the block that carries the label and every sentence that
links it. The list is printed at every run, and an entry that admits no name is a failure.

Each failure is printed as file:line: the name and the criterion. --list prints every name
found with its verdict.

Not tested are the numbers of an explanation, each of which is the result of a formula, a
constant of a program or a published value, and a configuration that is described and not
named by a code string, as the time-dependent tier or a link to the page of an example.
Fenced code is not read. A facility missing from the lists below is not found.

Standard library only, so the docs job runs it without an environment.
"""
import argparse
import ast
import json
import re
import sys
from pathlib import Path

from check_page_kinds import contents, head_text, tags_of

GENESIS4_CASES = ("Benchmark1-SASE", "Benchmark3-EEHG", "Benchmark4-UndErrors")
FACILITIES = ("SwissFEL", "LCLS", "LCLS-II", "LCLS-II-HE", "FLASH", "SACLA", "SCSS",
              "European XFEL", "EuXFEL", "PAL-XFEL", "FERMI", "SPARC", "SPARC_LAB", "LEUTL",
              "TTF", "VISA", "SXFEL", "SHINE", "DCLS", "CLARA", "MaRIE")
# Benchmark1-SASE is here as well, since the glossary gives the Aramis line that second name.
FEL_LINES = ("Aramis", "Athos", "FLASH1", "FLASH2", "SASE1", "SASE2", "SASE3", "Benchmark1-SASE")

# The attributes of an element that take a name, which the input schema does not hold.
ATTRIBUTES = {"fel_method": ("averaged", "unaveraged")}

EXCEPTIONS = (
    ("docs/fel-physics.md", "fig-fp-lcls",
     "the introduction shows the growth of the pulse energy in a run of the program"),
)

CONFIGURATION_WORD = r"(?:examples?|tiers?|sections?|checks?)"
INPUT_WORD = r"(?:tables?|keys?|values?|attributes?|rows?|columns?|parts?)"
CODE_SPAN = re.compile(r"(`+)(.+?)\1")
LINK_TARGET = re.compile(r"\]\((?:<[^>]*>|[^)\s]*)(?:\s+\"[^\"]*\")?\)")
LABEL_LINK = re.compile(r"\]\(<?([^)#\s>]*)#([A-Za-z0-9_:.-]+)>?\)")
LABEL_LINE = re.compile(r"^\(([A-Za-z0-9_:.-]+)\)=\s*$")
LABEL_OPTION = re.compile(r"^\s*:(?:label|name):\s*(\S+)\s*$")
OPTION = re.compile(r"^\s*:([a-z-]+):\s*(.*)$")
FENCE = re.compile(r"^\s*(`{3,}|~{3,}|:{3,})\s*(.*)$")
DIRECTIVE = re.compile(r"^\{([\w:-]+)\}\s*(.*)$")
CODE_DIRECTIVES = ("code", "code-block", "code-cell", "math")
MEASUREMENTS = re.compile(r"^#{1,6}\s+Measurements\s*$")
OWN_LINE = re.compile(r"^\s*(?:#{1,6}\s|\||[-*]\s|\d+\.\s)")
SENTENCE_END = re.compile(r"[.?!][)\]\"'*]*\s+(?=[A-Z0-9\[`$(*])")
ABBREVIATION = re.compile(r"(?:\b(?:Eqs?|Figs?|Refs?|Secs?|al|cf|vs|No|Phys|Rev|Lett|Nucl|"
                          r"Instrum|e\.g|i\.e)|\b[A-Z])\.$")


def configurations(root):
    """{name: what it is} for the examples, the tiers, the sections and the Genesis4 cases."""
    names = {c: "Genesis4 case" for c in GENESIS4_CASES}
    suite = (root / "tests" / "run_fel_validation.sh").read_text(encoding="utf-8")
    for variable, what in (("SECTION_ORDER", "section"), ("TIERS", "tier")):
        m = re.search(rf'^{variable}="([^"$]+)"', suite, re.M)
        if not m:
            raise SystemExit(f"check_explanations: tests/run_fel_validation.sh sets no {variable}")
        names.update({n: what for n in m.group(1).split()})
    tree = ast.parse((root / "tests" / "scripts" / "compare_fel.py").read_text(encoding="utf-8"))
    levels = [ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
              and getattr(n.targets[0], "id", "") == "TOLERANCE"]
    if not levels:
        raise SystemExit("check_explanations: tests/scripts/compare_fel.py sets no TOLERANCE")
    names.update({n: "tier" for n in levels[0]})
    names.update({d.name: "example" for d in (root / "examples").iterdir()
                  if (d / "README.md").is_file()})
    return names


def input_words(root):
    """{word: the code strings that show it is the word of the input}.

    A value has the keys and attributes that take it, by short and by full name. A key has
    its full name. A table has the full names of its keys."""
    words = {}
    for attribute, values in ATTRIBUTES.items():
        for v in values:
            words.setdefault(v, set()).add(attribute)
    schema = json.loads((root / "python" / "lucifer" / "schema.json").read_text(encoding="utf-8"))
    for table, entry in schema["properties"].items():
        for key, spec in entry.get("properties", {}).items():
            full = f"{table}.{key}"
            words.setdefault(table, set()).add(full)
            words.setdefault(key, set()).add(full)
            for v in spec.get("enum", ()):
                words.setdefault(v, set()).update((key, full))
    return words


def page_lines(root, page, fragment=None):
    """The lines of a page as (file, line number, line), with its includes expanded."""
    lines = (root / page).read_text(encoding="utf-8").split("\n")
    first, last = 0, len(lines)
    if fragment:
        after, before = fragment
        first = next((i + 1 for i, x in enumerate(lines) if after and after in x), 0)
        last = next((i for i in range(first, last) if before and before in lines[i]), last)
    out, i = [], first
    while i < last:
        m = FENCE.match(lines[i])
        d = DIRECTIVE.match(m.group(2)) if m else None
        if not (d and d.group(1) == "include"):
            out.append((page, i + 1, lines[i]))
            i += 1
            continue
        options = {}
        i += 1
        while i < last and lines[i].strip() != m.group(1):
            o = OPTION.match(lines[i])
            if o:
                options[o.group(1)] = o.group(2).strip()
            i += 1
        i += 1
        target = (Path(page).parent / d.group(2).strip()).as_posix()
        out += page_lines(root, target, (options.get("start-after"), options.get("end-before")))
    return out


def paragraphs(lines, has_record):
    """The text of an explanation as (file, [(line number, text)], in a worked example,
    labels), one for each paragraph, heading, list item, table row and directive title.

    The labels are those of the blocks about the text. None is returned where the page has a
    record and no heading Measurements."""
    out, group, blocks, in_code = [], [], [], None

    def close():
        if group:
            out.append((group[0][0], [(n, t) for _, n, t in group],
                        any(b["example"] for b in blocks), [b["labels"] for b in blocks]))
            group.clear()

    for f, n, line in lines:
        m = FENCE.match(line)
        if in_code:
            if m and m.group(1).startswith(in_code) and not m.group(2):
                in_code = None
            continue
        if m:
            close()
            d = DIRECTIVE.match(m.group(2))
            if d and d.group(1) in CODE_DIRECTIVES:
                in_code = m.group(1)
            elif d:
                blocks.append({"fence": m.group(1), "example": d.group(1) == "prf:example",
                               "labels": set()})
                if d.group(2):
                    group.append((f, n, d.group(2)))
                    close()
            elif blocks and not m.group(2) and m.group(1) == blocks[-1]["fence"]:
                blocks.pop()
            elif m.group(1)[0] != ":":
                in_code = m.group(1)
            continue
        if has_record and not blocks and MEASUREMENTS.match(line):
            close()
            return out
        o = LABEL_OPTION.match(line)
        if o and blocks:
            blocks[-1]["labels"].add(o.group(1))
            continue
        if not line.strip() or LABEL_LINE.match(line):
            close()
            continue
        if OWN_LINE.match(line) or OPTION.match(line):
            close()
        group.append((f, n, line))
        if re.match(r"^\s*(?:#{1,6}\s|\|)", line) or OPTION.match(line):
            close()
    close()
    return None if has_record else out


def sentences(text):
    """The (start, end) of each sentence. A code string holds no end of a sentence."""
    masked = CODE_SPAN.sub(lambda m: "`" + "x" * (len(m.group(0)) - 2) + "`", text)
    spans, start = [], 0
    for m in SENTENCE_END.finditer(masked):
        if ABBREVIATION.search(masked[start:m.start() + 1]):
            continue
        spans.append((start, m.end()))
        start = m.end()
    return spans + [(start, len(text))]


def named_configuration(code, configs):
    """The configuration that a code string names, or None."""
    bare = code.strip().strip("\"'").rstrip("/")
    if bare in configs:
        return bare
    m = re.search(r"(?:^|[\s/])examples/([\w-]+)(?=[/\s.]|$)", code)
    return m.group(1) if m and configs.get(m.group(1)) == "example" else None


def is_input_word(name, text, span, codes, words):
    """Whether a name of two senses is the word of the input, by the rules of the header."""
    if name not in words:
        return False
    before, after = text[:span[0]], text[span[1]:]
    for word, answer in ((CONFIGURATION_WORD, False), (INPUT_WORD, True)):
        if (re.search(rf"\b{word}\s+$", before, re.I) or
                re.match(rf"\s+{word}\b", after, re.I)):
            return answer
    # A code string may set the key, as fel_method = unaveraged does.
    return any(re.match(rf"\[?{re.escape(w)}\b(?!\.)", c.strip()) for c in codes for w in words[name])


def judge(page, lines, has_record, names):
    """Every name of a page as (file, line, name, criterion, verdict), None for a failure,
    with the labels of the exceptions that admitted one. None where the record is missing."""
    configs, words, places, references = names
    found, used = [], set()
    parts = paragraphs(lines, has_record)
    if parts is None:
        return None
    excepted = {label for p, label, _ in EXCEPTIONS if p == page}
    for f, group, example, labels in parts:
        text, starts = "", []
        for n, t in group:
            starts.append((len(text), n))
            text += t + "\n"
        line_at = lambda at: [n for s, n in starts if s <= at][-1]
        spans = list(CODE_SPAN.finditer(text))
        codes = [m.group(2) for m in spans]
        hits = []
        for m in spans:
            name = named_configuration(m.group(2), configs)
            if name:
                word = is_input_word(name, text, m.span(), codes, words)
                hits.append((m.start(), name, 1, "word of the input" if word else None))
        blank = lambda m: " " * len(m.group(0))
        for m in places.finditer(LINK_TARGET.sub(blank, CODE_SPAN.sub(blank, text))):
            hits.append((m.start(), m.group(0), 2, None))
        for at, name, criterion, verdict in sorted(hits):
            a, b = next(s for s in sentences(text) if s[0] <= at < s[1])
            links = LABEL_LINK.findall(CODE_SPAN.sub(blank, text[a:b]))
            passage = excepted & (set().union(*labels) | {x for file, x in links if not file})
            if example:
                verdict = "in a worked example"
            elif not verdict and criterion == 2 and any(x in references for _, x in links):
                verdict = "with a reference"
            elif not verdict and passage:
                verdict = "exception " + ", ".join(sorted(passage))
                used |= passage
            found.append((f, line_at(at), name, criterion, verdict))
    return found, used


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", default=Path(__file__).resolve().parents[2], type=Path)
    ap.add_argument("--list", action="store_true", help="print every name with its verdict")
    args = ap.parse_args()
    root = args.root.resolve()

    configs = configurations(root)
    alternatives = sorted(set(FACILITIES + FEL_LINES), key=len, reverse=True)
    places = re.compile(r"(?<![\w-])(?:" + "|".join(map(re.escape, alternatives)) + r")(?!\w|-[A-Z])")
    references = {m.group(1) for m in map(LABEL_LINE.match, (root / "docs" / "references.md")
                                          .read_text(encoding="utf-8").split("\n")) if m}
    names = (configs, input_words(root), places, references)

    problems, pages, n_names, used = [], 0, 0, set()
    for f in contents(root):
        page = f"docs/{f}"
        path = root / page
        tags = tags_of(head_text(path)) if path.suffix == ".md" and path.is_file() else None
        if not tags or "explanation" not in tags:
            continue
        pages += 1
        result = judge(page, page_lines(root, page), "record" in tags, names)
        if result is None:
            problems.append(f"{page}: tagged explanation and record, with no heading Measurements")
            continue
        found, admitted = result
        used |= {(page, label) for label in admitted}
        n_names += len(found)
        for file, n, name, criterion, verdict in found:
            if args.list:
                print(f"{verdict or 'FAILS':28s} {criterion}  {name:18s} {file}:{n}")
            if verdict:
                continue
            if criterion == 1:
                problems.append(f"{file}:{n}: {name}: criterion 1, the {configs[name]} is named "
                                "by a code string outside a prf:example block")
            else:
                problems.append(f"{file}:{n}: {name}: criterion 2, the facility or FEL line is "
                                "named in a sentence with no link to a label of references.md")

    for page, label, reason in EXCEPTIONS:
        print(f"check_explanations: exception {page}#{label}: {reason}")
        if (page, label) not in used:
            problems.append(f"{page}: the exception {label} admits no name: remove its entry")
    if not pages:
        problems.append("docs/myst.yml: no page of its toc is tagged explanation")
    if problems:
        print("\n".join(problems))
        print(f"check_explanations: {len(problems)} failures")
        return 1
    print(f"check_explanations: {pages} explanations, {n_names} names of a configuration, a "
          "facility or an FEL line, each admitted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
