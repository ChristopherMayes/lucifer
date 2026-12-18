---
tags: [how-to]
---

# Changing the program

This page is a guide for a reader who changes Lucifer. It describes the structure of the source, the [FEL segment](glossary.md#gl-fel-segment) in the source, the files of the repository and the printed texts that the checks read, and it states how a build obtains its version and how a change is merged. Building and running the program are the subjects of [](user-guide.md), and the tests that every change passes are described in [](validation.md).

(dev-structure)=
## The structure of the program

Lucifer is laid out as Tao is. The structures of the input are in `fel_struct`, with the defaults in their declarations. The reader of the input is confined to `fel_input_mod`, and it reads through the schema of `fel_schema_mod`, one table of every key with its type, its unit, its bounds and the component that it fills: `[run]`, `[window]`, `[beam]` with `[beam.resample]`, `[field]`, `[wake]`, `[space_charge]` and `[bmad]`, and the lattice at the top. The work is in the modules of the library, `fel_setup_mod`, `fel_init_mod`, `fel_track_line_mod` and `fel_io_mod`, over one explicit `fel_run_struct`.

An error of the library returns to its caller, and the program `lucifer` decides. Two sets of refusals stop within the library: those of `fel_assert_wiggler_sane` in `fel_track_mod` ([](#dev-segment)) and those of `fel_fp32_mod`. `track_fel_line` is re-entrant: two calls in one process are bit-identical to two processes, and `programs/lucifer_smoke_test.f90` drives the library with no input file ([](validation.md#val-the-programs-own-identities)).

The averaged step of a segment is `fel_track_und_step` of `fel_track_mod`, and the unaveraged step is `fel_unavg_step` of `fel_unaveraged_mod`. The packed arrays of a [slice](glossary.md#gl-slice) hold the coordinates of Bmad, `(x, px/p0, y, py/p0, z, pz)`, and a weight for each particle, which is the charge of the [macroparticle](glossary.md#gl-macroparticle) in coulombs and corresponds to `coord_struct%charge` ([](#sec-chart)). The particles are in the packed arrays at all times except inside `track1_bunch` and in the writing of a beam file, for each of which `fel_slice_to_bunch` copies a slice to a bunch. `coord_struct` does not enter the loop of the FEL step. Between the segments, in the [seam](glossary.md#gl-seam), the slice is converted by plain copies, `track1_bunch` tracks it, and the field passes through `wavefront_drift`. Every routine that reads the field record in the order of time takes the index of a plane from `fel_field_index` ([](#sec-slippage)).

(dev-segment)=
## The FEL segment in the source

The refusals of an [FEL segment](glossary.md#gl-fel-segment) guard silent failures where Lucifer claims the element, in the setup pass that reads `fel_method` ([](#ug-segment)). Any later is too late, since the missing-`b_max` lattice otherwise dies downstream on an unrelated generation message. The refusals live in one routine, `fel_assert_wiggler_sane`, since a second copy would mask the removal of either under mutation testing. The refusal of a tilt on a helical element is the exception, and it stands in `setup_fel_elements` as well. The refusals are permanent checks of the [validation suite](glossary.md#gl-validation-suite).

Outside the [walk](glossary.md#gl-walk) a segment is tracked by Bmad's standard kernel, because its `tracking_method` is `bmad_standard`. Lucifer supplies `track1_custom_ptr` and `make_mat6_custom_ptr`, both delegating to `track_a_wiggler`, for an element whose `tracking_method` is `custom` and so names some other program's tracking. Both are needed when that happens. `mat6_calc_method` resolves to custom alongside the tracking method, and Bmad calls through a null `make_mat6_custom_ptr`, a jump to address zero, if a program sets only the tracking hook.

(dev-files)=
## The files of the repository

Each module of `src` and each program of `programs` has a section in [](generated/api.md), which is generated from the headers of the source. Each check script of `tests/scripts` is described in the section of [](validation.md) that records its levels, and [](validation.md#val-what-is-tested) tabulates the tests. The physics is in the pages that [](fel-physics.md) outlines, and the examples are in [](generated/examples/examples.md).

| Path | Described in |
|---|---|
| `src/fel_beam_mod.f90` | [](generated/api.md#api-fel-beam-mod) |
| `src/fel_track_mod.f90` | [](generated/api.md#api-fel-track-mod) |
| `src/fel_import_mod.f90` | [](generated/api.md#api-fel-import-mod), with the checks of the [resampler](glossary.md#gl-resampler) in [](validation.md#val-distribution-import-a-bunchstruct) |
| `src/fel_collective_mod.f90` | [](generated/api.md#api-fel-collective-mod) |
| `src/fel_unaveraged_mod.f90` | [](generated/api.md#api-fel-unaveraged-mod) |
| `programs/lucifer.f90` | [](generated/api.md#api-lucifer) |
| `tests/run_fel_validation.sh` | [](validation.md#val-validation-from-one-command) |
| `tests/scripts/compare_fel.py`, `tests/scripts/plot_fel_compare.py` | [](validation.md#val-validation-from-one-command), [](validation.md#val-tiers-drawn) |
| `tests/scripts/check_shot_noise.py`, `tests/scripts/check_sase_startup.py` | [](validation.md#val-shot-noise-under-weights) |
| `tests/scripts/check_load.py` | [](validation.md#val-the-load-path) |
| `tests/scripts/check_import.py` | [](validation.md#val-distribution-import-a-bunchstruct) |
| `tests/scripts/check_migration.py` | [](validation.md#val-slice-migration-under-weights) |
| `tests/scripts/check_collective.py` | [](validation.md#val-wakes-and-space-charge) |
| `tests/scripts/check_seam_wake.py` | [](validation.md#val-bmad-element-wakes-across) |
| `tests/scripts/check_unaveraged.py` | [](validation.md#val-the-unaveraged-mode-fc) |
| `tests/run_perf_benchmark.sh` | [](performance.md), [](validation.md#val-parallelism-openmp-over-slices) |

The following files are described on no other page.

| Path | Contents |
|---|---|
| `tests/scripts/bunchfile.py` | Reads and writes the openPMD-beamphysics bunch files `beam.position_file` reads, for the checks that build a bunch outside the [loader](glossary.md#gl-load) |
| `tests/genesis4/steady_state/Aramis-ss.in`, `tests/genesis4/Aramis.lat` | Genesis4 input file: Benchmark1-SASE steady state, modified as documented in the input file header |
| `tests/genesis4/steady_state/Aramis-1seg.in`, `tests/genesis4/Aramis-1seg.lat` | Genesis4 input file: one undulator segment, importing the same dumps |
| `tests/genesis4/time_dependent/Aramis-td.in`, `Aramis-td-1seg.in` | Genesis4 input files: the time-dependent pair, 32 slices with shot noise |
| `tests/genesis4/time_dependent/Aramis-td-sase.in` | Genesis4 input file: pure SASE, the time-dependent [window](glossary.md#gl-window) with the seed removed (`power = 0`), writing its own shared dumps |
| `tests/genesis4/collective/` | Genesis4 input files: the collective [tiers](glossary.md#gl-tier), importing the shared time-dependent dumps |
| `tests/genesis4/sweep/Aramis-td-s12.in`, `tests/run_delz_sweep.sh` | The coarse-step measurement: one shared dump at `sample = 12`, Lucifer runs at several `ds_step` values (wrapper lattices overriding that attribute). Its record is [](validation.md#val-the-coarsestep-measurement) |
| `tests/bmad/aramis.bmad`, `aramis_1seg.bmad` | The Bmad lattices: real wiggler elements, `b_max` encoding aw = 0.84853 exactly in Bmad's constants |
| `tests/bmad/unavg_probe_*.bmad` | The paired coupling probes (12/20 periods, planar and helical) |

(dev-refusals)=
## The printed texts that the checks read

No program should read the printout of a run ([](user-guide.md#ug-output)), with one exception. A check must recognize a refusal, and the checks of the validation suite therefore match the text of a refusal together with a nonzero exit status, in `run_assert_refusal` of `tests/run_fel_validation.sh` and in `tests/scripts/check_program.py`. The words of a refusal are printed in capitals, and the name of a key within it is printed as the input file writes it.

Four other printed texts are matched by a check: the warning of the header on a transform for which the wisdom file holds no plan, in `tests/scripts/check_fft_plan.py`, the warning of the loader, in `tests/scripts/check_shot_noise.py`, the line `Device backend:` of `lucifer --version`, in `tests/run_fel_validation.sh`, and the output of `lucifer --help` and of `lucifer` without an argument, in `tests/scripts/check_program.py`.

A change to one of these texts is made in one commit with the check that reads it. No other printed text is held by a check.

(dev-version)=
## The version of a build

Releases are tags of the form `v<version>` on GitHub, the first `v0.1.0`. The build takes its version from the first of four sources, in `cmake/LuciferVersion.cmake`. The first is `-DLUCIFER_VERSION=<version>` on the configure line. The second is `git describe --tags --dirty` in a checkout, which gives `v0.1.0` on the tag and `v0.1.0-3-g<hash>` three commits after it, `0.0.0-g<hash>` in a checkout with no tag, and adds `-dirty` when the tree has uncommitted changes. The third is the `describe-name` line of `.git_archival.txt`, which `git archive` fills in a release archive, so a build from GitHub's archive of a tag carries the tag. The last is `0.0.0-unknown`, with a note at configure time. The version is read again at every build, so a new commit or tag needs no reconfigure. The version and the soversion of the shared library are the exception: they are set when the build is configured. The version shows in three places: `lucifer --version` prints it with the Bmad version, the header of every run prints it on one line with the Bmad version, and the [stats file](glossary.md#gl-statistics-file) records it as `meta/lucifer_version`. The Python package takes its version from the same tag through setuptools-scm, in Python's own form, `0.1.0` on the tag and `0.1.1.dev3+g<hash>` three commits after it.

(dev-merge)=
## Merging a change

A change is merged into `main` as one pull request, from a branch, with the [keystone](glossary.md#gl-keystone) passed on every commit before the branch is pushed. The pull request's title is the change's subject in the form of a commit subject, its description is the content of the entry `docs/changelog.md` carries for the change, set in paragraphs and bullets rather than pasted as one block, and its label is `added`, `changed` or `fixed`. The Linux job runs on the pull request, so a defect the other platform carries fails there before the merge. On a pull request its debug build runs the refusals and the [tiers](glossary.md#gl-tier), and the [check sections](glossary.md#gl-validation-suite) run on that build on the push to `main` ([the Linux CI job](validation.md#val-linux-ci)). The merge is a rebase, never a squash, so each commit is merged as it was validated and its message stays the record a reader finds at `git log`. A release's notes are generated by GitHub from the pull requests merged since the last tag, grouped by those labels as `.github/release.yml` says, and open with a link to the changelog's section for the release, which stays the detailed record.
