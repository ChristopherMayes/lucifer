"""The keystone as one pytest suite (docs/validation.md, val-what-is-tested).

The keystone is the run every commit passes before it lands. Its five jobs are the
validation suite, tests/run_fel_validation.sh, on the debug build and on the release
build, Bmad's own regression suite, the wavefront validation and the examples, and each
must pass its tolerances. The generated pages are then regenerated and must equal the
committed ones, so a recorded digit that moves fails the keystone. A commit that means
to change a generated page reviews and commits it, and the next keystone must reproduce
it exactly. No job judges a wall clock.

Five jobs run once, at the same time. Each runs from an absolute working directory with
its own log. Every outcome is kept: a zero return, a nonzero return, a launch that
failed, a job that timed out. Five tests read those outcomes, one each. A sixth test
regenerates the twelve page sets and requires the Markdown diff to be empty. Before it
runs a generator, the sixth test verifies for itself that all five outcomes are present
and successful. So it does not lean on test order and cannot pass on a partial run.
Nothing here builds. Both trees are prerequisites and are checked before any job
launches, since the validation suite reads the source tree throughout.

    BUILD_PRODUCTION=N util/conda_compile
    util/conda_compile
    <bmad-fel-validate python> -m pytest tests/test_keystone.py -v

What the contract means in practice:

- Selecting one job test still runs all five jobs. The fixture is session scoped, so
  the smallest selection costs a whole keystone.
- xdist is refused (conftest.py beside this file). A session fixture runs once per
  worker, so a parallel run would launch the five jobs several times over, into the
  same work directories.
- The regeneration test writes into the tree: the twelve generated page sets, under
  docs/generated and, for the schema and the models, python/lucifer. The keystone writes
  them by design. An empty diff then shows
  that the committed pages agree with what the sources generate.
- A job that runs past its timeout is killed as a process group. Each job is started in
  its own session, so the group is the shell wrapper and everything it launched, the
  tracker binaries and the check scripts included. A timeout on the wrapper alone would
  leave those running against the work directory of the next keystone.
- The artifacts of a session (the five logs, the two results files and the two work
  directories) live under one fresh directory named in the session header. Where
  KEYSTONE_ARTIFACTS is set they live there instead. They are kept, since a failure is
  read from them.

The five check scripts are unchanged. This file launches them as the commands of
docs/developing.md do (dev-keystone-jobs). A retyped recipe twice launched the
validation suite from a directory an earlier command had moved into, ran four jobs of
five, and reported a complete keystone from a one-line log. This file replaces the
retyping.
"""

from __future__ import annotations

import dataclasses
import os
import pathlib
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import pytest

# Four locations. Each defaults to the layout of a Lucifer source tree inside the Bmad
# checkout, which then runs with nothing set. This is the rule of util/locations.sh,
# which the shell scripts source.
#   The Lucifer source is this file's tree.
#   The Bmad source, with the regression suite and its debug binaries, is BMAD_DIR,
#     else DIST_BASE_DIR as util/dist_source_me exports it, else the Lucifer source's parent.
#   The two binary directories default to build-debug/bin and build-release/bin at the
#     Lucifer root, where util/conda_compile builds. LUCIFER_DEBUG_BIN and
#     LUCIFER_PRODUCTION_BIN name them elsewhere.
# A relative value is taken against the directory pytest was started in. Every job is
# handed the absolute values, since the jobs run from the Lucifer source and a relative
# path would mean something else there.
LUCIFER = pathlib.Path(__file__).resolve().parents[1]


def bmad_source() -> tuple[pathlib.Path, list[str]]:
    """The Bmad checkout, and the notes on any variable passed over.

    A variable naming a directory with no util/dist_source_me is passed over. The
    reason: dist_source_me uses BMAD_DIR as a loop variable and leaves it at the
    checkout's util/ once sourced. DIST_BASE_DIR, which it exports, still names the
    checkout.
    """
    notes = []
    for var in ("BMAD_DIR", "DIST_BASE_DIR"):
        value = os.environ.get(var)
        if not value:
            continue
        path = pathlib.Path(os.path.abspath(value))
        if (path / "util" / "dist_source_me").is_file():
            return path, notes
        notes.append(f"{var}={value} holds no util/dist_source_me and is passed over")
    return LUCIFER.parent, notes


BMAD, BMAD_NOTES = bmad_source()
DEBUG_BIN = pathlib.Path(os.path.abspath(os.environ.get("LUCIFER_DEBUG_BIN") or LUCIFER / "build-debug" / "bin"))
PRODUCTION_BIN = pathlib.Path(os.path.abspath(os.environ.get("LUCIFER_PRODUCTION_BIN") or LUCIFER / "build-release" / "bin"))
# What every job is handed: each value as it was given, made absolute, with no symbolic
# link followed. openPMD-beamphysics is not a location. It is a package installed in the
# interpreter's environment, which every job inherits.
LOCATIONS = {"BMAD_DIR": str(BMAD),
             "LUCIFER_DEBUG_BIN": str(DEBUG_BIN), "LUCIFER_PRODUCTION_BIN": str(PRODUCTION_BIN)}
DEBUG_EXE = DEBUG_BIN / "lucifer"
PRODUCTION_EXE = PRODUCTION_BIN / "lucifer"
FEL_VALIDATION = LUCIFER / "tests" / "run_fel_validation.sh"
WAVEFRONT = LUCIFER / "tests" / "wavefront" / "run_validation.sh"
EXAMPLES = LUCIFER / "examples" / "run_examples.sh"
SCRIPTS = LUCIFER / "tests" / "scripts"
GENERATED = LUCIFER / "docs" / "generated"

# One hour a job. The keystone takes nine minutes cold, so a job still running at an
# hour has hung. Its process group is then killed rather than waited on.
TIMEOUT_S = 3600

JOB_NAMES = ("debug", "production", "regression", "wavefront", "examples")


@dataclasses.dataclass(frozen=True)
class Job:
    """One keystone job: what to run, where, with what, and for how long at most."""
    name: str
    argv: tuple[str, ...]
    cwd: pathlib.Path
    env: tuple[tuple[str, str], ...] = ()
    timeout: float = TIMEOUT_S


@dataclasses.dataclass
class Outcome:
    """What one job did. error is set when the job did not run to a return code."""
    name: str
    log: pathlib.Path
    returncode: int | None = None
    error: str | None = None
    seconds: float = 0.0

    @property
    def passed(self) -> bool:
        return self.error is None and self.returncode == 0


@dataclasses.dataclass
class Keystone:
    artifacts: pathlib.Path
    outcomes: dict[str, Outcome]


def performance_cores() -> int:
    """The cores the static allocation in jobs() divides. These are the performance
    cores on a Mac and the logical cores elsewhere."""
    for args in (["sysctl", "-n", "hw.perflevel0.physicalcpu"], ["sysctl", "-n", "hw.ncpu"]):
        try:
            n = int(subprocess.run(args, capture_output=True, text=True, check=True).stdout)
            if n > 0:
                return n
        except (OSError, ValueError, subprocess.CalledProcessError):
            pass
    return os.cpu_count() or 4


def jobs(art: pathlib.Path) -> tuple[Job, ...]:
    """The five jobs as docs/developing.md (dev-keystone-jobs) gives them, with this session's artifacts.

    The static allocation. The machine's performance cores are divided once, here, and
    every job spends what it is handed and no more.
      Each validation pass is handed the whole count in --cpus. Its check sections run
        cores/4 at once, and each section's pools take the cores over that number
        (run_fel_validation.sh).
      The two passes' device sections share one lock, since the device is one resource.
      The examples take two workers.
      The regression suite and the wavefront validation take one process each.
    The sum at the widest is two passes at the full count, two example runs at the
    thread count their runtime chooses, and two more processes. That sum is above the
    core count by choice. docs/validation.md (val-the-keystone-rule) records the wall
    times that set it.
    """
    cores = performance_cores()
    lock = (("LUCIFER_DEVICE_LOCK", str(art / "device.lock")),)
    # The two passes reach their tier blocks together. Eleven single-thread processes a
    # pass make twenty-two on twelve cores. The debug pass, which finishes last, runs
    # its tiers first and then writes a marker. The production pass holds its own tier
    # block until that marker appears and runs the rest of its work meanwhile.
    tiers = str(art / "tiers-debug.done")
    return (
        Job("debug", (str(FEL_VALIDATION), "--exe", str(DEBUG_EXE), "--build", "debug",
                      "--results", str(art / "fel-debug.txt"),
                      "--work-dir", str(art / "wd-dbg"), "--cpus", str(cores),
                      "--tiers-marker", tiers), LUCIFER, lock),
        Job("production", (str(FEL_VALIDATION), "--exe", str(PRODUCTION_EXE), "--build", "production",
                           "--results", str(art / "fel-prod.txt"),
                           "--work-dir", str(art / "wd-prd"), "--cpus", str(cores),
                           "--wait-tiers", tiers), LUCIFER, lock),
        Job("regression", (sys.executable, "-m", "pytest", "test_fortran.py",
                           f"--bmad-bin={BMAD / 'debug' / 'bin'}"), BMAD / "regression_tests"),
        Job("wavefront", (str(WAVEFRONT),), LUCIFER),
        # Two workers for the examples, this job's whole allocation while the five run
        # together. At one worker the examples job finishes last. At two the debug pass
        # finishes last. Three workers slowed the validation passes by more than they
        # saved. docs/validation.md (val-the-keystone-rule) records the wall times. A
        # standalone run of run_examples.sh takes its own default instead.
        Job("examples", (str(EXAMPLES), "--no-figures", "--jobs", "2"), LUCIFER),
    )


def run_job(job: Job, log: pathlib.Path) -> Outcome:
    """Run one job to its return code, or to a recorded failure, never to an exception."""
    out = Outcome(job.name, log)
    t0 = time.monotonic()
    env = dict(os.environ, **LOCATIONS, **dict(job.env))
    try:
        with open(log, "w") as lf:
            proc = subprocess.Popen(list(job.argv), cwd=str(job.cwd), env=env,
                                    stdout=lf, stderr=subprocess.STDOUT,
                                    start_new_session=True)
            try:
                out.returncode = proc.wait(timeout=job.timeout)
            except subprocess.TimeoutExpired:
                # Kill the wrapper's whole process group, and not the wrapper alone.
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait()
                out.error = f"timed out after {job.timeout:.0f} s; process group killed"
    except Exception as exc:                       # a launch that never became a process
        out.error = f"launch failed: {type(exc).__name__}: {exc}"
    out.seconds = time.monotonic() - t0
    return out


def tail(log: pathlib.Path, n: int = 40) -> str:
    try:
        lines = log.read_text(errors="replace").splitlines()
    except OSError as exc:
        return f"(log unreadable: {exc})"
    return "\n".join(lines[-n:])


def preflight() -> None:
    """What must be true before a single job launches."""
    missing = [str(p) for p in (DEBUG_EXE, PRODUCTION_EXE) if not os.access(p, os.X_OK)]
    if missing:
        pytest.fail("both builds are prerequisites and the suite never builds; missing: "
                    + ", ".join(missing) + " (LUCIFER_DEBUG_BIN and LUCIFER_PRODUCTION_BIN name "
                    "the binary directories where they are not beside the Lucifer source)")
    if not (BMAD / "regression_tests" / "test_fortran.py").is_file() or not (BMAD / "debug" / "bin").is_dir():
        pytest.fail(f"no Bmad source with its regression suite and a debug build at {BMAD} "
                    "(BMAD_DIR names the Bmad checkout where it is not the Lucifer source's parent)")
    # The release comparison's own cases, then the Bmad found against lucifer/BMAD_RELEASE,
    # the same routine the build script and the Linux CI job call.
    check = LUCIFER / "util" / "bmad_release_check"
    for arg in ("--self-test", str(BMAD)):
        r = subprocess.run([str(check), arg], capture_output=True, text=True)
        for line in r.stdout.splitlines():
            print(f"keystone: {line}")
        if r.returncode != 0:
            pytest.fail(f"bmad_release_check {arg} refused:\n{r.stdout}{r.stderr}")
    missing = [str(p) for p in (FEL_VALIDATION, WAVEFRONT, EXAMPLES) if not os.access(p, os.X_OK)]
    if missing:
        pytest.fail("keystone scripts not executable: " + ", ".join(missing))
    if "bmad-fel-validate" not in sys.executable:
        pytest.fail("run this suite with the bmad-fel-validate interpreter, which runs the "
                    f"regression suite and the generators; got {sys.executable}")
    if shutil.which("git") is None:
        pytest.fail("git is needed for the regeneration diff")
    # Bmad writes a digested copy beside each lattice it parses and reads it back while
    # bmad_inc_version$ matches, which a release can leave unchanged while it renumbers
    # the attribute indices the copy was written with. Bmad's own regression tests then
    # read their lattices at the old indices and fail, as three did at 20261023-0 against
    # files the 20261018-0 build had written, while a fresh checkout passed. Every digested
    # file under both trees goes before a job launches, so each run parses what the
    # source says.
    stale = [f for root in (BMAD / "regression_tests", LUCIFER)
             for f in root.rglob("*.digested*") if f.is_file()]
    for f in stale:
        f.unlink()
    print(f"keystone: removed {len(stale)} digested lattice files under {BMAD / 'regression_tests'} and {LUCIFER}")


@pytest.fixture(scope="session")
def keystone() -> Keystone:
    """Launch the five jobs at once and keep every outcome.

    A failed job does not fail the fixture. The tests read the outcomes. A failed
    preflight does fail it, before any job launches.
    """
    preflight()
    chosen = os.environ.get("KEYSTONE_ARTIFACTS")
    art = pathlib.Path(chosen).resolve() if chosen else \
        pathlib.Path(tempfile.mkdtemp(prefix="lucifer-keystone-"))
    art.mkdir(parents=True, exist_ok=True)
    print(f"\nkeystone: five jobs, Lucifer {LUCIFER}, Bmad {BMAD}, artifacts in {art}")
    for note in BMAD_NOTES:
        print(f"keystone: {note}")
    outcomes: dict[str, Outcome] = {}
    with ThreadPoolExecutor(max_workers=len(JOB_NAMES)) as pool:
        futures = {j.name: pool.submit(run_job, j, art / f"{j.name}.log") for j in jobs(art)}
        for name, fut in futures.items():
            try:
                outcomes[name] = fut.result()
            except Exception as exc:                   # run_job does not raise. A pool fault lands here.
                outcomes[name] = Outcome(name, art / f"{name}.log",
                                         error=f"runner failed: {type(exc).__name__}: {exc}")
    for name in JOB_NAMES:
        o = outcomes[name]
        state = "passed" if o.passed else (o.error or f"exit {o.returncode}")
        print(f"keystone: {name:11s} {o.seconds:7.1f} s  {state}")
    return Keystone(art, outcomes)


@pytest.mark.parametrize("name", JOB_NAMES)
def test_job(keystone: Keystone, name: str) -> None:
    o = keystone.outcomes.get(name)
    assert o is not None, f"{name}: no outcome recorded"
    assert o.passed, (f"{name}: {o.error or f'exit {o.returncode}'} after {o.seconds:.0f} s\n"
                      f"log: {o.log}\n{tail(o.log)}")


def test_regeneration(keystone: Keystone) -> None:
    """Regenerate the twelve page sets and require no diff, after all five jobs passed.

    The prerequisite is checked here and not inherited from the five tests above, since
    those may be deselected or ordered after this one. A partial or failed run fails
    this test. It never skips it.
    """
    bad = [n for n in JOB_NAMES if not keystone.outcomes.get(n, Outcome(n, pathlib.Path())).passed]
    if bad:
        pytest.fail("regeneration refused: these jobs did not pass: " + ", ".join(bad)
                    + f" (artifacts in {keystone.artifacts})")
    art = keystone.artifacts
    generators = (
        (str(SCRIPTS / "report_validation.py"), "--debug", str(art / "fel-debug.txt"),
         "--production", str(art / "fel-prod.txt"), "--out", str(GENERATED / "validation-measured.md")),
        (str(SCRIPTS / "report_api.py"), "--code", str(LUCIFER / "src"),
         "--code", str(LUCIFER / "programs"), "--out", str(GENERATED / "api.md")),
        # The Python package's reference, from its own docstrings.
        (str(SCRIPTS / "report_python_api.py"), "--out", str(GENERATED / "python-api.md")),
        # The input file's schema, from the production binary into the package, the models the
        # package generates from it, and the key tables.
        (str(PRODUCTION_EXE), "--schema", str(LUCIFER / "python" / "lucifer" / "schema.json")),
        (sys.executable, "-m", "lucifer.generate"),
        (str(SCRIPTS / "report_input_keys.py"), "--schema", str(LUCIFER / "python" / "lucifer" / "schema.json"),
         "--out", str(GENERATED / "input-keys.md")),
        (str(SCRIPTS / "report_examples.py"), "--examples", str(LUCIFER / "examples"),
         "--out", str(GENERATED / "examples")),
        # The startup-noise page's tables, from the committed JSON of the driver's runs. The
        # driver runs on demand, so this costs no run.
        (str(SCRIPTS / "report_startup_noise.py"), "--json", str(GENERATED / "startup-noise"),
         "--out", str(GENERATED / "startup-noise-measured.md")),
        # The spectral propagator's page: its tables, figures and diagrams from the committed
        # record of spectral_field.py's runs, which run on demand, so this costs no run.
        (str(SCRIPTS / "report_spectral.py"), "--json", str(GENERATED / "spectral" / "measured.json"),
         "--out", str(GENERATED / "spectral"), "--page", str(GENERATED / "spectral-measured.md")),
        # The shot-noise page's tables, arithmetic on the closed form, and its figures, whose
        # measured points are the levels page's rows written above.
        (str(SCRIPTS / "report_shot_noise.py"), "--out", str(GENERATED / "shot-noise.md")),
        (str(SCRIPTS / "shot_noise_figures.py"), "--levels", str(GENERATED / "validation-measured.md"),
         "--out", str(GENERATED / "shot-noise")),
        # The layouts page runs its own fixtures with the production executable. A failed
        # fixture fails this test, keeps its log in the artifact directory and leaves the
        # committed page as it was, since the generator writes the page whole or not at all.
        (str(SCRIPTS / "report_layouts.py"), "--exe", str(PRODUCTION_EXE),
         "--out", str(GENERATED / "layouts.md"), "--log", str(art / "layouts.log")),
        # The tier figures and their captions, from the production pass's kept work
        # directory. The captions carry each figure's largest differences, so they are
        # diffed with the pages below, and the figures stay out of the diff.
        (str(SCRIPTS / "report_tier_figures.py"), "--work-dir", str(art / "wd-prd"),
         "--results", str(art / "fel-prod.txt"), "--out", str(GENERATED / "validation"),
         "--page", str(GENERATED / "validation-figures.md")),
        # The undulator-radiation page's figures, captions and table, from the curves the
        # production pass's undulator-spectrum section wrote in its kept work directory.
        (str(SCRIPTS / "report_undulator_spectrum.py"), "--work-dir", str(art / "wd-prd"),
         "--out", str(GENERATED / "undulator-spectrum"), "--page", str(GENERATED / "undulator-spectrum.md")),
        # The table and the fitted coefficients of the radiation that migration adds to a load of
        # beamlets, from the committed file of its measurements. The figure is drawn by hand.
        (str(LUCIFER / "docs" / "figures" / "migration_radiation_figure.py"), "--no-figure",
         "--page", str(GENERATED / "migration-radiation.md")),
    )
    for gen in generators:
        # A Python generator runs under this interpreter; the tracker's --schema and the
        # package's module run as they are.
        cmd = [sys.executable, *gen] if gen[0].endswith(".py") else list(gen)
        r = subprocess.run(cmd, cwd=str(LUCIFER), capture_output=True, text=True)
        assert r.returncode == 0, f"{pathlib.Path(gen[0]).name} exited {r.returncode}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}"
    # The Markdown only. The figures are committed and a plotting library upgrade
    # rewrites them all with no physics moving (docs/validation.md).
    r = subprocess.run(["git", "diff", "--exit-code", "--stat", "--",
                        "docs/generated/*.md", "python/lucifer/schema.json", "python/lucifer/models.py",
                        "docs/generated/examples/*.md", "examples/measured.tsv"],
                       cwd=str(LUCIFER), capture_output=True, text=True)
    assert r.returncode == 0, ("a generated page moved after regeneration; a moved digit is a bug, "
                               "not a new baseline:\n" + r.stdout)
