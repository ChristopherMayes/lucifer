---
tags: [how-to]
---

# User guide

Each guide of this section gives the steps of one task. A reader who has not yet run Lucifer installs it and then follows the quickstart notebook, which makes one run and shows its output.

| Task | Guide |
|---|---|
| To install the program | [](install.md) |
| To install the program on a Cray system | [](install-cray.md) |
| To make a first run | [The quickstart notebook](notebooks/quickstart.ipynb) |
| To write an undulator as an [FEL segment](glossary.md#gl-fel-segment) of the lattice, and to choose the FEL method | [](fel-segment.md) |
| To choose how the beam is loaded, and to run with [slice migration](glossary.md#gl-migration) | [](beam-load.md) |
| To set up a run that starts from noise | [](unseeded-run.md) |
| To run an example, to change a key on the command line, to set the threads, and to track a part of the line | [](run.md) |
| To write an input file in Python | [The notebook of the input file](notebooks/input.ipynb), and [](python.md) |
| To read the files of a run | [The notebook of the output](notebooks/output.ipynb), and [](reading-output.md) |

(ug-related)=
## The other pages

The guides state no more than a task requires, and they link to the pages that hold the rest.

- What the program accepts and what it writes: [](command-line.md) for the command, its options and the files of a run, [](input-reference.md) for every key of the input file, [](printout.md) for the printout, and [](glossary.md) for the terms.
- The physics and the numerical method: the pages that [](fel-physics.md) outlines.
- The evidence: [](validation.md) for the levels to which the program is held, and [](performance.md) for its run times.
- A change to the program: [](developing.md) for the structure of the source, the build in detail and the merging of a change.
