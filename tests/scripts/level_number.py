"""The form of a number on the page of measured levels, written and read back.

report_validation.py writes each number of docs/generated/validation-measured.md with
write_number(), and a program that takes a number from that page reads it with
read_number(). shot_noise_figures.py is one.

    from level_number import read_number, write_number
    write_number(x, digits, trim=False)
    read_number(text)

A number from 0.1 to below 10000 in magnitude is a plain decimal, as 0.39150. Any other is
a mantissa and a power of ten whose exponent is a superscript of the text, by the sup role
of MyST:

    1.8020 × 10{sup}`−2`

Zero is 0. A minus sign is U+2212. The spaces about the multiplication sign are no-break
spaces, U+00A0, so that a number stands on one line of a cell.
"""

import re

MINUS = "\u2212"
NBSP = "\u00a0"
TIMES = f"{NBSP}\u00d7{NBSP}"

# A power of ten alone, or a decimal with or without a power of ten.
NUMBER = re.compile(rf"({MINUS}?)(?:10\{{sup\}}`({MINUS}?\d+)`"
                    rf"|(\d+(?:\.\d+)?)(?:{TIMES}10\{{sup\}}`({MINUS}?\d+)`)?)")


def write_number(x, digits, trim=False):
    """The text of the float x at the given count of significant digits. With trim, a number
    that those digits state exactly is written without the zeros that end them, and without
    a mantissa of 1 before a power of ten. A number that they round keeps them all.

    The text is read back before it is returned, and a number that read_number() does not
    return at its printed digits is refused. That includes one that is not finite."""
    rounded = f"{x:.{digits - 1}e}"
    text = _form(rounded, trim and float(rounded) == x)
    try:
        back = read_number(text)
    except ValueError:
        back = None
    if back != float(rounded):
        raise ValueError(f"the number {x!r} is written as {text!r}, which reads back as {back!r}")
    return text


def _form(rounded, trim):
    """The text of a number given as digits and an exponent, as 1.8020e-02."""
    if "e" not in rounded:
        return rounded
    mantissa, exponent = rounded.split("e")
    e = int(exponent)
    sign = MINUS if mantissa.startswith("-") else ""
    figures = mantissa.lstrip("-").replace(".", "")
    if not figures.strip("0"):
        return "0"
    if trim:
        figures = figures.rstrip("0")
    if -1 <= e <= 3:
        figures = "0" * -e + figures
        whole = max(e, 0) + 1
        figures = figures.ljust(whole, "0")
        return sign + figures[:whole] + ("." + figures[whole:] if figures[whole:] else "")
    power = f"10{{sup}}`{str(e).replace('-', MINUS)}`"
    if trim and figures == "1":
        return sign + power
    return sign + figures[0] + ("." + figures[1:] if figures[1:] else "") + TIMES + power


def read_number(text):
    """The number that a text of write_number() states. A text of another form is refused."""
    m = NUMBER.fullmatch(text)
    if m is None:
        raise ValueError(f"not a number of the page of levels: {text!r}")
    sign, power, decimal, exponent = m.groups()
    return float((sign + (decimal or "1") + "e" + (power or exponent or "0")).replace(MINUS, "-"))
