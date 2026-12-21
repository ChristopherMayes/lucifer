"""Record what a check measured, beside the line it prints.

A check script prints one line per check: the name, the value it measured, the bound it
held the value to, and ok or FAIL. The validation suite reads only the exit status, so the
measured values reached the documentation by hand. record() writes the same facts as
one line of the results file, and the documentation is generated from them.

    from checkrec import record
    record(name, value, bound, kind, passed, why=None)

name    the check's printed name, unique within its section, since the generator pairs
        the debug and production records by it.
value   the number measured, or None when the check has no number (a message matched).
bound   the tolerance or bound the value was held to: a number, or [lo, hi] for a range,
        or None.
kind    how the value met the bound: "max" (value <= bound), "min" (value >= bound),
        "range" (lo <= value <= hi), "equal" (value == bound), or "bool" (no number).
passed  whether the check passed, as the script itself judged it.
why     a statement of a few sentences: what the value is, what it is compared with and
        the reason for the bound. The generator writes it as a note under the table of
        the section on the page of levels, so it is written as text of the manual and
        holds no measured value. A call may omit it, and the check is then written
        without one.

The line is written to the file named by LUCIFER_CHECK_RECORD, which run_fel_validation.sh
sets for each section, with the section's name from LUCIFER_CHECK_SECTION, as

    check|{"section": ..., "name": ..., "value": ..., "bound": ..., "kind": ..., "pass": ...}

with the keys "why" and "group" added where the call has them.

A script states what its section checks with purpose(text), a paragraph that the
generator writes under the section's heading. A script whose checks fall into parts
records a part inside

    with group(key, title, text):
        ...

and each check recorded there belongs to the group. The generator writes a group under a
heading of its own, with its title and its paragraph, after the checks of the section
that belong to none. Either is written as the line

    purpose|{"section": ..., "group": ..., "title": ..., "text": ...}

A statement or a paragraph is checked where it is given, in a run by hand as well: it is
one line of text that ends with a full stop.

The validation suite appends each section's file to its results file beside the section's
outcome. With LUCIFER_CHECK_RECORD unset, as in a script run by hand, record() does
nothing, so a script behaves the same inside and outside the validation suite.
"""

from __future__ import annotations

import contextlib
import json
import math
import os

KINDS = ("max", "min", "range", "equal", "bool")

_GROUP = None   # The key of the group that the checks being recorded belong to.


def _number(x):
    """A JSON number for a value, None for no value. NaN and infinities become strings,
    since JSON has no spelling for them and a reader must still see them."""
    if x is None or isinstance(x, bool):
        return x
    if isinstance(x, (list, tuple)):
        return [_number(v) for v in x]
    try:
        f = float(x)
    except (TypeError, ValueError):
        return str(x)
    if math.isnan(f) or math.isinf(f):
        return repr(f)
    if isinstance(x, int):
        return x
    return f


def _text(text, what):
    """A statement or a paragraph as the page takes it: one line that ends with a full stop."""
    if not isinstance(text, str) or not text.strip():
        raise ValueError(f"{what} is empty")
    text = " ".join(text.split())
    if not text.endswith("."):
        raise ValueError(f"{what} does not end with a full stop: {text[-60:]!r}")
    return text


def _write(kind, row):
    path = os.environ.get("LUCIFER_CHECK_RECORD")
    if path:
        with open(path, "a") as fh:
            fh.write(kind + "|" + json.dumps(row) + "\n")


def record(name: str, value, bound=None, kind: str = "max", passed: bool = True, why=None) -> None:
    """Append one check record to the file LUCIFER_CHECK_RECORD names, if set."""
    if kind not in KINDS:
        raise ValueError(f"record kind {kind!r} is not one of {KINDS}")
    row = {"section": os.environ.get("LUCIFER_CHECK_SECTION", ""), "name": str(name),
           "value": _number(value), "bound": _number(bound), "kind": kind, "pass": bool(passed)}
    if why is not None:
        row["why"] = _text(why, f"the statement of the check {name!r}")
    if _GROUP is not None:
        row["group"] = _GROUP
    _write("check", row)


def purpose(text: str) -> None:
    """Record the paragraph that states what the section of this script checks."""
    _write("purpose", {"section": os.environ.get("LUCIFER_CHECK_SECTION", ""), "group": None,
                       "title": None, "text": _text(text, "the purpose of the section")})


@contextlib.contextmanager
def group(key: str, title: str, text: str):
    """Record the checks made inside the block as the group key, with its title and the
    paragraph that states what the group checks."""
    global _GROUP
    if _GROUP is not None:
        raise ValueError(f"the group {key!r} is opened inside the group {_GROUP!r}")
    _write("purpose", {"section": os.environ.get("LUCIFER_CHECK_SECTION", ""), "group": key,
                       "title": title, "text": _text(text, f"the purpose of the group {key!r}")})
    _GROUP = key
    try:
        yield
    finally:
        _GROUP = None
