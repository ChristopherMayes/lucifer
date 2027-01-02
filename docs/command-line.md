---
tags: [reference]
---

(ug-command-line)=
# The command line and the files of a run

This page describes the command `lucifer`: its forms, its options and its exit status, the files that a run reads and writes, and the files that are kept in the cache directory. The steps of a run are given in [](#ug-running), and the keys of the input file are defined in [](input-reference.md).

## The forms of the command

The command line has six forms.

| Form | What the program does |
|---|---|
| `lucifer [options] <input.toml> [<table>.<key>=<value> ...]` | Runs the input file, with the keys named after it set to the values given |
| `lucifer` | Prints a summary of its use: the version, the form of the command, three examples and the address of this manual |
| `lucifer -h`, `lucifer --help` | Prints every argument and option, and the files that every run writes |
| `lucifer -V`, `lucifer --version` | Prints the version of Lucifer, the version of Bmad it was built against and the [device](glossary.md#gl-device) backend of the build |
| `lucifer --schema <file>` | Writes the schema of the input file to the file named, as JSON Schema ([](input-reference.md)) |
| `lucifer --fft-wisdom [<points> ...]` | Measures the plans of the transverse transform for the square grids named, each by its number of points on a side, and adds them to the wisdom file ([](#ug-cache)). With no grid named, the grids are the seven powers of two from 32 to 2048 |

A run takes four options.

| Option | Effect |
|---|---|
| `--progress <mode>`, `--progress=<mode>` | The report of the tracking: `bar`, one line that is rewritten in place, `table`, one row at each element end, or `none`. The default is `bar` on a terminal and `table` elsewhere |
| `--ascii`, `--unicode` | The characters in which the boxes of the printout are drawn. The default is Unicode where the locale is UTF-8 and ASCII elsewhere |
| `--verbose` | The messages of the setup and of the lattice parser of Bmad are printed as well, and after the run the time of every phase |

The input file is the first argument that is not an option, and each later argument that is not an option sets a key. An option of a run may stand anywhere among them. `--help`, `--version`, `--schema` and `--fft-wisdom` are recognized as the first argument alone.

The exit status is 0 for a run that finished, and for a run that `run.load_only` stopped after the header. It is 1 where the run is refused, by the reader of the input file, by the parser of the lattice, by the setup or during the tracking, and where no input file is named among the arguments. It is 2 for an error of use: no argument at all, an option that the program does not know, a mode that `--progress` does not take, or a grid of `--fft-wisdom` that is not a number of points.

(ug-override)=
## A key set on the command line

A key of the input file is set on the command line, after the input file, as `table.key=value`:

```
lucifer lucifer.toml beam.n_particle=4096 run.out_root=s7
```

The value is written as in TOML: a number, `true` or `false`, a quoted string or a list in brackets. A value of a key that holds a string may be written without quotes, since the shell removes them, and the program restores them. The lattice, the one key outside a table, is set as `lattice=<file>`.

The keys of the command line are read after the input file and through the same schema. Their order has no effect. An unknown key, a key in the wrong table, a value of the wrong type and a value outside its bounds are therefore refused as they are in the input file ([](input-reference.md)). In the header of the printout a row whose value was set on the command line carries the mark `~`, and the file `<out_root>.resolved.toml` states the same in a comment ([](#ug-output)). The echo of the input in `meta/input_echo` of the [statistics file](glossary.md#gl-statistics-file) and the record under `params/` hold the values as the run used them. A scan over one key is therefore a loop of the shell over one input file.

(ug-files)=
## The files of a run

A run reads two files that the user writes: the input file, and the Bmad lattice that the key `lattice` of the input file names. A lattice may call another and change it, as the variants of the examples do. A beam or a field may also be read from a file ([the input reference](input-reference.md#param-beam-beam-file)).

Every file that a run writes is named from `run.out_root`. The files ending in `.h5` are HDF5: the statistics file is a `bmad-stats` file, and the files of the beam and of the field are openPMD. The files ending in `.txt` are tables of text, one for each subject. The `output` part of the closing block of the printout lists the files that the run wrote, with their sizes.

| File | Written | Contents |
|---|---|---|
| `<out_root>.stats.h5` | By every run | The [statistics file](glossary.md#gl-statistics-file): the record of the run along the line, with the settings, the derived quantities and the result ([](reading-output.md)) |
| `<out_root>.resolved.toml` | By every run, before the header is printed | The input file with every key filled ([](#ug-output)) |
| `<out_root>-final.wf.h5` | By every run that tracks | The field at the exit |
| `<out_root>-final.beam.h5` | Under `run.write_final_beam`, which is on unless `beam.load_mode = "electrons"` | The beam at the exit, with the weight of each particle |
| `<out_root>-initial.beam.h5`, `-initial.wf.h5` | Under `run.write_initial` or `run.load_only` | The beam and the field before the tracking |
| `<out_root>-at<n>-<element>.beam.h5`, `.wf.h5` | For each element that `run.dump_beam_at` or `run.dump_field_at` names, `n` being its index in the lattice | The beam or the field at that element ([the input reference](input-reference.md#param-global-dump-beam-at)) |
| `<out_root>-<record>.beam.h5`, `.wf.h5` | Under `run.dump_at_comb`, the record written in six digits | The [frames](glossary.md#gl-frame): the beam and the field at each record of the [comb](glossary.md#gl-comb) ([the input reference](input-reference.md#param-global-dump-at-comb)) |
| `<out_root>-pulse.wf.h5` | Under `run.keep_escaped_field`, which is on by default, where light has left the [window](glossary.md#gl-window) | The whole pulse at the exit ([the input reference](input-reference.md#param-global-keep-escaped-field)) |
| `<out_root>-escaped.wf.h5` | Under `run.write_escaped`, where light has left the window | Each [slice](glossary.md#gl-slice) of the field as it left the window ([the input reference](input-reference.md#param-global-write-escaped)) |
| `<out_root>.diag.txt` | Under `run.write_diag` | One row for each slice at each record, in the quantities that Genesis4 writes, for the comparison of the two programs |
| `<out_root>.ledger.txt` | Where a segment has the unaveraged method | The balance of energy of the unaveraged method, one row at each record ([](#sec-ledger)) |
| `<out_root>.import.txt` | By the [resampler](glossary.md#gl-resampler), by the keep mode and by the load of electrons from a bunch file | The record of the load: the current of each slice, with the moments of the bunch from the resampler, or the count and the first moments of each slice from the keep mode. It is written when the beam is loaded, and therefore also under `run.load_only` |
| `<out_root>.migration.txt` | Under `run.migrate` | One row for each event of [slice migration](glossary.md#gl-migration): the position, the particles moved, the charge dropped, the residual of the continuity of the phase and the smallest distance in phase of any particle examined from a slice boundary. A summary of the run follows the rows |
| `<out_root>.wake.txt` | In a run with the [chamber wake](input-reference.md#param-wake-on) | The rate of energy loss of each slice from the chamber wake, one block at each position where the wake is evaluated |
| `<out_root>.fp32.txt` | Under `run.fp32_check` | The differences between the single-precision copy of the FEL step and the step itself, quantity by quantity ([the input reference](input-reference.md#param-global-fp32-check)) |

The rows of the statistics file along the line are those of the comb `run.comb_ds_save`, and an element end is a row at every setting ([the input reference](input-reference.md#param-global-comb-ds-save)). Its group `meta/` holds the input, the name of the lattice file, the time and the versions. The name of the user and the working directory are added under `run.record_environment` alone ([the input reference](input-reference.md#param-global-record-environment)).

A field file of a harmonic $h$ above the fundamental carries `-h<h>` before `.wf.h5`, as in `<out_root>-final-h3.wf.h5`. At a position from which a run can be continued, the files of the beam and of the field hold in addition the group `lucifer/checkpoint`, which a continuation reads ([the input reference](input-reference.md#param-global-continuation), [](reading-output.md)). `tests/scripts/convert_genesis.py` converts a beam file or a field file to the conventions of Genesis4 and back.

Four files are written where the input file or the environment names them, and not beside `run.out_root`: the bunch as a distribution file of Genesis4 under `beam.write_genesis_dist`, the bunch as an openPMD file under `beam.write_openpmd_file`, the kernels of the chamber wake under `wake.write_kernels`, and the times of the threads where the environment variable `LUCIFER_THREAD_TIMES` names a file ([](performance.md#perf-reproducing)). The files that are shared among runs are the subject of [](#ug-cache).

(ug-cache)=
## The cache directory

Three files are kept outside any run, since more than one run uses each of them. The files of one run are listed in [](#ug-files). The three are in one directory, `lucifer`, of the cache directory of the user. The cache directory is `XDG_CACHE_HOME` where that environment variable is set, and `.cache` of the home directory otherwise, on Linux and on macOS alike. By default the directory is therefore `~/.cache/lucifer`. Each file has a variable or a key that places it elsewhere.

| File in `~/.cache/lucifer` | Written by | Read by | Placed elsewhere by |
|---|---|---|---|
| `fft-wisdom-<FFTW version>-<signature>-<system>-<processor>.txt` | `lucifer --fft-wisdom`, and nothing else | every run, once at its start, under `run.fft_plan = "wisdom"` | `run.fft_wisdom_file`, or the environment variable `LUCIFER_FFT_WISDOM_FILE` |
| `genesis-refs/` | the [validation suite](glossary.md#gl-validation-suite), `tests/run_fel_validation.sh` | the validation suite | the environment variable `LUCIFER_GENESIS_CACHE` |
| `device.lock` | the validation suite | the validation suite | the environment variable `LUCIFER_DEVICE_LOCK` |

`tests/scripts/check_cache_page.py` holds this table to the code: each file that a script or the program places in the directory has a row, and the file and the variable of each row are in the code.

### The wisdom file

The wisdom file holds the plans of the transverse transform that `lucifer --fft-wisdom` measured on the computer, in the text format of FFTW ([the input reference](input-reference.md#param-global-fft-wisdom-file)). Its name contains the version and the signature of FFTW and the system and the processor of the build, as in `fft-wisdom-fftw-3.3.11-93a54889-Darwin-arm64.txt`, and the command prints the complete path when it has written the file. It is the one file of the directory that the program itself reads, and its size is a few kilobytes ([the record](#val-guide-kept)).

`lucifer --fft-wisdom` measures the transforms of the square grids that are named by their numbers of points on a side, or of the powers of two from 32 to 2048 where none is named. A grid whose plan the source records for this build, or that the file already contains, is not measured, and a command that measures nothing leaves the file unchanged. The signature is a number of eight hexadecimal digits that FFTW computes from its own code. FFTW accepts a text of its own version and signature alone, and two builds of one version can have different signatures. Each build that measures plans therefore writes a file of its own, and leaves the file of another build as it is.

Until 2026-12-30 the name had no signature. A file with such a name is still read where no file has the present name and the FFTW of the build accepts the text, so that a run repeats the plans of the file. The command does not change that file. If it measures a grid that the file does not contain, it writes the plans of the file and the new plan to a file of the present name.

On an x86 processor the plans that FFTW can make depend on the vector instructions of the processor. A home directory that is shared by computers of different processors therefore requires one file for each kind of processor, which a path in `run.fft_wisdom_file` or in `LUCIFER_FFT_WISDOM_FILE` names.

The file can be removed without harm to a later run. A run then takes the plan that FFTW estimates for each transform that the file served, and states so in a warning ([](#ug-output)), and the command writes the file again. With the estimated plan a transform of 256 points on a side is slower by a factor of two to three ([](performance.md#perf-the-transform-length)). On a Mac with Apple silicon the source contains the plans for a grid whose number of points is a power of two, and a run on such a grid requires no file. The plans measured the second time are not necessarily those measured the first, and two plans of one transform differ in the last bit of every output. A user who requires old runs to repeat to the last bit therefore keeps the file, in the cache directory or under a path that `run.fft_wisdom_file` names, and does not remove it with the rest of a cache.

Of the three files, a program that is run by hand uses the wisdom file alone. Neither the validation suite nor `examples/run_examples.sh` reads a wisdom file unless `LUCIFER_FFT_WISDOM_FILE` names one, so that the recorded levels do not depend on a file of the computer that recorded them.

### The files of the validation suite

`genesis-refs/` holds the runs of Genesis4 with which the validation suite compares, one directory for each set. The name of a set is a key of the reference program, of its version and of its input files. A set is a few tenths of a gigabyte ([the record](#val-guide-kept)), and the sets of earlier versions and input files remain until they are removed. The directory can always be removed, and one run of the suite fills it again.

`device.lock` is an empty file that the two passes of the suite lock in turn, so that one device section runs at a time ([](validation.md#val-the-keystone-rule)).
