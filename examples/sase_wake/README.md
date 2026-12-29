# Chamber wakes on the SASE run

The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot sase_wake.stats.h5

This is the `../sase` run through a deliberately narrow copper chamber of 0.5 mm radius, with the undulator gap wake and a 100 nm rough surface added. All three wake families are transcribed from Genesis 1.3 Version 4 (Genesis4) and act as a per-slice energy-loss rate. The resistive wall acts through the numerical impedance of Bane and Stupakov, the gap wake is convolved with dI/ds, and roughness acts through the complex-q contour (the manual's [wakes section](../../docs/collective-effects.md#sec-wakes)).

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, with a uniform current of 3.0 kA over a window of 96 slices of 3 wavelengths.

The chamber is a demonstration case. At 5.8 GeV and 1 Angstrom a normal chamber's wake is small, and this radius makes the physics visible in one run.

On this input the run writes the per-slice energy-loss rate to `sase_wake.wake.txt` at 1.94 to 121.5 keV/m across the window. The head slices lose least, because the wake is causal and the head has little charge ahead of it. The mean energy drops over the 57 m line by the energy change in the table, and the drop varies across the window by the span the table gives at the exit. The drop is visible in the energy panel against the initial spread. The SASE still lases, to an exit power below the `../sase` run's. The measured quantities are in the table below on the example's page. The power of an unseeded run depends on the grid and the particle count of its input ([SASE convergence](../../docs/startup-noise.md)).

The same resistive-wall kernel applied through Bmad's own wake machinery instead of the transcribed model is `../bmad_wake`, which carries both runs and their agreement. What a loss this size does to the ponderomotive phases is `../migration`.

The run reports the split between the mode and the wide-angle emission of the point beamlets. That emission comes from macroparticles that occupy one grid point each, and no real beam radiates it ([SASE convergence](../../docs/startup-noise.md)). At the exit the power outside the split angle is about a percent of the power inside it, so the exit power is the mode. With the filter off the same input file reports far more power, nearly all of it that emission. The wake's effect is measured on the beam and on the energy panel, which the split does not touch.

The run takes about half a minute.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/sase_wake.md).
