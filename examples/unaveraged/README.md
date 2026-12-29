# The FEL with no period averaging

The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_averaged.toml
    python -m lucifer.plot unaveraged.stats.h5

This is one seeded steady-state segment tracked with no period averaging and no resonance approximation (the manual's [unaveraged-mode section](../../docs/unaveraged-mode.md#sec-unaveraged)). The particles ride the real helical field, quiver and all, at 20 integration substeps per period with sin^2 entry and exit ramps, and the radiation is a co-evolving kick. Nothing in this path knows the coupling factor `fc`: the energy exchange is what the Lorentz force does.

The line is one undulator segment of the Aramis line ([`../aramis.bmad`](../README.md#the-aramis-line)): a helical undulator of 3.99 m with a period of 15 mm and an rms undulator parameter of 0.849, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

The mode is `seg1.bmad`'s own `fel_method`, `unaveraged`. The substep count and the ramp length are global switches, `run.unaveraged_steps_per_period` and `run.unaveraged_ramp_periods`, at their defaults here. `lucifer_averaged.toml` runs the identical configuration through the averaged default, with a lattice that calls the same file and overrides that one attribute.

On this input the two gain curves agree in ln P at the segment exit to under one part in a thousand, and the table below carries both exit powers. Those are two independent formulations of the same physics, sharing no approximation, and the agreement is what pins the averaged mode's coupling factor. `lucifer_averaged.toml` states `run.source_filter = false`, since the unaveraged mode builds no source to filter and the two must compare like for like. The validation suite measures the factor itself to about 6e-4 with dedicated probes ([validation](../../docs/validation.md)).

The run also writes `unaveraged.ledger.txt`: beam energy relative to the reference and window field energy per record, whose sum is conserved. The validation suite checks the closure at 1e-4 of the turnover under a strong-exchange probe.

One segment sits in the lethargy regime, so the plot shows the two curves overlaid rather than a gain curve. The seed diffracts and exponential growth is only beginning at the exit. For the same comparison over a full line, with one segment unaveraged among eleven averaged ones, see `../mixed_line`.

The run takes about five seconds, against under a second for the averaged twin.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/unaveraged.md).
