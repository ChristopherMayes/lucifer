# Pure SASE: the time-dependent run with nothing external

The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot sase.stats.h5

This is self-amplified spontaneous emission from nothing but the electrons. The loader generates a time window of slices spaced an integer number of wavelengths apart, imposes physical shot noise by weighted Fawley loading, and starts the field dark (`seed_power = 0`). The FEL then grows through the full line with slippage active. Before imposing the noise the loader verifies the quiet floor, and the stats file records the floor as `setup/quiet_floor`, the electrons of the fullest slice as `setup/electrons_per_slice` and the noise level as `setup/shot_noise_ratio`. The noise level is therefore a reported number.

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, with a uniform current of 3.0 kA over a window of 96 slices of 3 wavelengths.

The exit power of a run like this one is set by the transverse cell size and the macroparticle count as much as by the physics, since each beamlet radiates into every angle the grid carries. The SASE convergence page measures that and says how to choose the grid, the window and the load. `run.source_filter = true` suppresses the wide-angle part, with its edge derived from the beam and the gain and shown as `filter edge` in the header's `derived` part. Every run also reports `power_inside_angle` beside the total power at each element end, so the separation is in the stats file without a dump.

The beam is a flat coasting bunch in Bmad's own vocabulary: `distribution_type(3) = "GRID"` over the window extent. The current is derived as `I = Q*c/extent`, so `bunch_charge` encodes 3 kA exactly.

On this input (`ran_seed` at its 12345 default) the startup power settles after the first segment, grows through the line, and fluctuates from slice to slice at the exit, which is the SASE fluctuation. The slice energy spread grows by a few percent over the line. The measured quantities are in the table below on the example's page: the power per slice after the first element, the exit power, its rms over mean across the slices, and the energy spread at the start and the exit. With the source filter off the same input file reports nearly two orders of magnitude more power at the exit, almost all of it the wide-angle emission of the point beamlets ([the convergence section](../../docs/source-filter.md#sec-convergence)).

Two features of the plot are physics and not artifacts. The total-power sawtooth is radiation slipping out of the head of a finite time window at each drift while fresh vacuum enters at the tail. Genesis 1.3 Version 4 (Genesis4) shows the same sawtooth, as does any finite window. Deep saturation of every slice needs a window longer than the total slippage. The per-slice lines in the power panel are the slippage cascade itself.

Most of the light this run makes leaves the window. The window's field energy peaks at 59 pJ and ends at 34 pJ, while the whole pulse, the window's energy and the light that slipped out of it, ends at 845 pJ. The summary figure draws the two energies in one panel. `run.keep_escaped_field` is on by default, so the run banks what slips out and writes the whole pulse at the exit as `sase-pulse.wf.h5`, 1.34 GB on this window, an openPMD wavefront file that openpmd-beamphysics reads ([reading an output file](../../docs/reading-output.md)). The `storage` part of the header states those bytes before the run tracks. `run.write_escaped = true` also writes the bank itself as `sase-escaped.wf.h5`, each slice as it left the window, 1.24 GB more. Setting `run.keep_escaped_field` to false drops the pulse, and the stats file still records the escaped and pulse energies.

The run reports the split between the mode and the wide-angle emission of the point beamlets. That emission comes from macroparticles that occupy one grid point each, and no real beam radiates it ([SASE convergence](../../docs/startup-noise.md)). The filter is on by default and this input file runs with it. At the exit the power outside the split angle is a few percent of the power inside it, so the exit power is the mode. With the filter off the same input file reports far more power, nearly all of it that emission. Four times the macroparticles is not enough on this window without the filter. Leaving the grid out of the input file derives a coarser grid with half the points of this one. Two grids a factor of two apart in cell size then agree to within ten percent once the artifact is gone.

The run takes about half a minute.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/sase.md).
