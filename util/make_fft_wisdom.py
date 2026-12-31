#!/usr/bin/env python3
"""Measure the FFTW plans of the transverse transform and record them in a Fortran source.

    util/make_fft_wisdom.py [--lib <libfftw3>] [--sessions 3] [--out src/wavefront_wisdom_mod.f90]

wavefront_fft2 (src/wavefront_mod.f90) transforms one n by n plane in place, forward and
backward, on a buffer of fftw_alloc_complex. FFTW's planner finds a fast plan for that
problem by timing candidates, and the plan it finds differs from one planning to the
next. This script plans once, at FFTW_PATIENT, for every power-of-two n from 32 to 2048,
and writes FFTW's record of the plans it chose, its wisdom, into the module
wavefront_wisdom_mod. The planner of wavefront_fft2 then makes those same plans in every
run, from the text and with no timing.

One session plans every size in turn, the wisdom accumulating, so the plans of one
session agree with each other where they share a part. Several sessions are run and the
one whose transforms are fastest is kept. The kept text is then read back into an empty
planner, and each size is planned from it alone and timed beside the estimated plan.

A wisdom text belongs to the build of FFTW it was measured with. FFTW compares a
signature of its own code with the one in the text, so that two builds of one version
can refuse each other's text, and wavefront_fft2 then plans with FFTW_ESTIMATE. The
module holds one text for each build that has been measured, under the first word of its
signature. This script adds the text of the library it is given, or replaces the text
that the same signature has, and leaves the other texts as they are.

Run this script on a computer doing nothing else, with the library a build links, and
commit the module. A replaced text moves every recorded digit of a run under that build,
in the last places. An added one moves none.
"""
import argparse
import ctypes
import ctypes.util
import datetime
import glob
import os
import platform
import re
import sys
import time

SIZES = [32, 64, 128, 256, 512, 1024, 2048]
FFTW_FORWARD, FFTW_BACKWARD = -1, 1
FFTW_ESTIMATE, FFTW_PATIENT, FFTW_WISDOM_ONLY = 1 << 6, 1 << 5, 1 << 21
LINE = 120     # The longest line of wisdom text in one Fortran string.


def find_library():
    """Return the path of libfftw3 in the active conda environment, or what the loader finds."""
    prefix = os.environ.get("CONDA_PREFIX", "")
    for name in ("libfftw3.dylib", "libfftw3.so"):
        path = os.path.join(prefix, "lib", name)
        if prefix and os.path.exists(path):
            return path
    return ctypes.util.find_library("fftw3")


def bind(path):
    """Load libfftw3 and declare the entry points this script calls."""
    lib = ctypes.CDLL(path)
    vp, ci, cu = ctypes.c_void_p, ctypes.c_int, ctypes.c_uint
    lib.fftw_alloc_complex.restype, lib.fftw_alloc_complex.argtypes = vp, [ctypes.c_size_t]
    lib.fftw_free.restype, lib.fftw_free.argtypes = None, [vp]
    lib.fftw_plan_dft_2d.restype, lib.fftw_plan_dft_2d.argtypes = vp, [ci, ci, vp, vp, ci, cu]
    lib.fftw_execute.restype, lib.fftw_execute.argtypes = None, [vp]
    lib.fftw_destroy_plan.restype, lib.fftw_destroy_plan.argtypes = None, [vp]
    lib.fftw_forget_wisdom.restype, lib.fftw_forget_wisdom.argtypes = None, []
    lib.fftw_export_wisdom_to_string.restype, lib.fftw_export_wisdom_to_string.argtypes = vp, []
    lib.fftw_import_wisdom_from_string.restype = ci
    lib.fftw_import_wisdom_from_string.argtypes = [ctypes.c_char_p]
    return lib


def plan_pair(lib, n, buf, flags):
    """Return the forward and backward in-place plans of an n by n transform, or None."""
    fwd = lib.fftw_plan_dft_2d(n, n, buf, buf, FFTW_FORWARD, flags)
    bwd = lib.fftw_plan_dft_2d(n, n, buf, buf, FFTW_BACKWARD, flags)
    if not fwd or not bwd:
        for plan in (fwd, bwd):
            if plan:
                lib.fftw_destroy_plan(plan)
        return None
    return fwd, bwd


def time_pair(lib, n, buf, pair):
    """Return the seconds of one transform, the best of five timings of a pair."""
    reps = max(2, (1 << 22) // (n * n))
    ctypes.memset(buf, 0, 16 * n * n)
    best = float("inf")
    for _ in range(5):
        t0 = time.perf_counter()
        for _ in range(reps):
            lib.fftw_execute(pair[0])
            lib.fftw_execute(pair[1])
        best = min(best, (time.perf_counter() - t0) / (2 * reps))
    return best


def session(lib, flags):
    """Plan every size in turn under flags and return the seconds of a transform at each."""
    seconds = {}
    for n in SIZES:
        buf = lib.fftw_alloc_complex(n * n)
        pair = plan_pair(lib, n, buf, flags)
        if pair is None:
            sys.exit(f"no plan for {n} by {n}")
        seconds[n] = time_pair(lib, n, buf, pair)
        for plan in pair:
            lib.fftw_destroy_plan(plan)
        lib.fftw_free(buf)
    return seconds


def exported(lib):
    """Return the planner's wisdom as text."""
    ptr = lib.fftw_export_wisdom_to_string()
    text = ctypes.string_at(ptr).decode("ascii")
    ctypes.CDLL(None).free(ctypes.c_void_p(ptr))
    return text


def signature_of(text):
    """Return the first word of the signature in the first line of a wisdom text."""
    m = re.match(r"\(fftw-\S+ fftw_wisdom #x([0-9a-f]{8})", text)
    if not m:
        sys.exit("the wisdom text opens with no signature")
    return m.group(1)


def package_of(path):
    """Return the version and build of the conda package fftw that holds a library, or ''."""
    meta = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(path))), "conda-meta")
    for name in sorted(glob.glob(os.path.join(meta, "fftw-[0-9]*.json"))):
        return os.path.basename(name)[len("fftw-"):-len(".json")]
    return ""


def heading(text, version, made_on, package, timings):
    """Return the comment block that stands over the lines of one text."""
    table = "\n".join(f"!   {n:5d}   {timings[n][0] * 1e6:10.1f}   {timings[n][1] * 1e6:10.1f}"
                      for n in SIZES)
    source = f"\n! The conda package fftw is {package}." if package else ""
    return f"""! Signature {signature_of(text)}, {version}, {made_on}.{source}
! One transform on one thread, in microseconds, as the script timed it:
!
!       n     estimated       wisdom
{table}
"""


def declaration(text):
    """Return the Fortran constant that holds the lines of one text."""
    pieces = []
    for line in text.splitlines():
        line = line.rstrip()
        while len(line) > LINE:
            cut = line.rfind(" ", 0, LINE)
            pieces.append(line[:cut])
            line = line[cut:]
        pieces.append(line)
    if any("'" in p for p in pieces):
        sys.exit("the wisdom text holds a quote, which the Fortran strings do not carry")
    rows = ", &\n".join(f"    '{p}'" for p in pieces)
    return f"""character({LINE}), parameter :: wf_wisdom_{signature_of(text)}(*) = [character({LINE}) :: &
{rows}]
"""


BLOCK = re.compile(r"(! Signature ([0-9a-f]{8}), .*?\n)\n(character\(\d+\), parameter :: wf_wisdom_\2.*?\]\n)", re.S)


def recorded(path):
    """Return the heading and the declaration of each text of a module, by signature."""
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        source = f.read()
    blocks = {sig: (head, decl) for head, sig, decl in BLOCK.findall(source)}
    if not blocks:
        sys.exit(f"{path} is there and holds no text that this script can read")
    return blocks


def fortran_source(blocks):
    """Return the module wavefront_wisdom_mod holding the texts, in the order of blocks."""
    texts = "\n".join(f"{head}\n{decl}" for head, decl in blocks.values())
    cases = "\n".join(f"case ('{sig}');  allocate (line, source = wf_wisdom_{sig})" for sig in blocks)
    return f"""!+
! Module wavefront_wisdom_mod
!
! The FFTW wisdom of the transverse transform, written by util/make_fft_wisdom.py.
! Do not edit this file: run the script and commit what it writes.
!
! wavefront_fft2 (wavefront_mod) transforms an n by n plane in place. The planner of
! FFTW finds a fast plan for that by timing, and what it finds differs from one planning
! to the next. A text of this module is its record of the plans one planning chose, for
! every power-of-two n from {SIZES[0]} to {SIZES[-1]}. wavefront_fft2_plan reads it and makes the same
! plans in every run.
!
! A build of FFTW accepts the text of its own signature alone, and two builds of one
! version can differ in it. The module holds one text for each build that was measured. A
! size that the text does not hold, or a build with no text here, is planned from a
! wisdom file or with FFTW_ESTIMATE.
!-

module wavefront_wisdom_mod

implicit none

! The lines of each text. A line of FFTW's is one or more elements here, and
! wavefront_wisdom_text joins them.

{texts}
contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine wavefront_wisdom_lines (signature, line)
!
! Routine to return the lines of the wisdom text that a build of FFTW accepts.
!
! Input:
!   signature  -- character(*): The build's signature (wavefront_fftw_build).
!
! Output:
!   line(:)    -- character({LINE}), allocatable: The lines, of size zero where the module
!                   holds no text of the build.
!-

subroutine wavefront_wisdom_lines (signature, line)

character(*) signature
character({LINE}), allocatable :: line(:)

!

select case (signature)
{cases}
case default;  allocate (line(0))
end select

end subroutine wavefront_wisdom_lines

end module
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lib", default=find_library(), help="libfftw3 to measure with")
    ap.add_argument("--sessions", type=int, default=3, help="planning sessions, the fastest kept")
    ap.add_argument("--out", default="src/wavefront_wisdom_mod.f90", help="the module to write")
    args = ap.parse_args()
    if not args.lib:
        sys.exit("no libfftw3 found: give --lib")
    lib = bind(args.lib)
    version = (ctypes.c_char * 64).in_dll(lib, "fftw_version").value.decode("ascii")

    lib.fftw_forget_wisdom()
    estimated = session(lib, FFTW_ESTIMATE)

    kept = None
    for k in range(args.sessions):
        lib.fftw_forget_wisdom()
        seconds = session(lib, FFTW_PATIENT)
        total = sum(seconds[n] / estimated[n] for n in SIZES)
        print(f"session {k + 1}: " + "  ".join(f"{n}: {seconds[n] * 1e6:.1f}" for n in SIZES)
              + f"   sum of ratios {total:.3f}")
        if kept is None or total < kept[0]:
            kept = (total, exported(lib))

    # The kept text, read back into an empty planner and planned from alone.
    lib.fftw_forget_wisdom()
    if not lib.fftw_import_wisdom_from_string(kept[1].encode("ascii")):
        sys.exit("the kept wisdom was not accepted on reading back")
    from_wisdom = session(lib, FFTW_PATIENT | FFTW_WISDOM_ONLY)
    timings = {n: (estimated[n], from_wisdom[n]) for n in SIZES}
    print(f"{'n':>6s} {'estimated':>12s} {'wisdom':>12s}   (microseconds a transform)")
    for n in SIZES:
        print(f"{n:6d} {estimated[n] * 1e6:12.1f} {from_wisdom[n] * 1e6:12.1f}")

    made_on = f"{platform.system()} {platform.machine()}, {datetime.date.today().isoformat()}"
    signature = signature_of(kept[1])
    blocks = recorded(args.out)
    done = "replaced" if signature in blocks else "added"
    blocks[signature] = (heading(kept[1], version, made_on, package_of(args.lib), timings),
                         declaration(kept[1]))
    with open(args.out, "w") as f:
        f.write(fortran_source(blocks))
    print(f"wrote {args.out}: {done} the text of {version}, signature {signature}, "
          f"{len(kept[1])} characters, one of {len(blocks)}")


if __name__ == "__main__":
    main()
