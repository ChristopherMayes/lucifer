# Longitudinal space charge

This example measures the two terms of the space-charge field of an FEL element separately ([space charge](../../docs/collective-effects.md#sec-spacecharge)): the long-range field between the slices, on a short bunch that does not radiate, and the short-range field within a wavelength, on a beam that the FEL has bunched. The example runs in four commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_off.toml
    lucifer lucifer_short_range.toml
    lucifer lucifer_switch_off.toml
    python -m lucifer.plot space_charge.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV and normalized emittances of 0.4 µm. In the three time-dependent runs, which are those of `lucifer.toml`, `lucifer_off.toml` and `lucifer_switch_off.toml`, the bunch is Gaussian with an rms length of 4 nm and a charge of 100 fC, which is 3.0 kA at its peak, with no energy spread, in a window of 80 slices of 3 wavelengths. The run of `lucifer_short_range.toml` is steady state, one slice with a current of 3.0 kA and an rms relative energy spread of 8.8e-5.

## The choices of the input files

- The lattice states where space charge acts. `sc_line.bmad` calls the shared lattice and sets the attribute of Bmad on the undulators, `undulator::*[SPACE_CHARGE_METHOD] = slice`, and `bmad.csr_and_space_charge_on = true` in the input file enables space charge for the lattice as a whole ([the table `space_charge`](../../docs/input-reference.md#input-space-charge)). The slices of the window are the bins of the solve, and the `n_bin` of the `space_charge_com` of Bmad is not used.
- The table `[space_charge]` holds the numbers of the solver and does not decide whether it runs. `rmax` is the radius of the radial grid, `nz` the number of longitudinal harmonics of the short-range field, `nphi` the number of its azimuthal modes, and `longrange = true` adds the long-range field.
- `lucifer.toml` describes a bunch of 4 nm, which is 13 attoseconds, with `beam.sig_z` and `beam.bunch_charge`. It sets `beam.sig_pz = 0` and `field.seed_power = 0`, and `beam.shot_noise = false`, where the default of a time-dependent run is true. The beam is therefore cold and does not radiate, and space charge is the only term that changes the energy of a particle. Both terms are configured: `nz = 2`, `nphi = 1` and `longrange = true`.
- `lucifer_off.toml` is the control. It differs from `lucifer.toml` in its lattice, `../aramis.bmad`, whose undulators have no `space_charge_method`, and it has neither the table `[space_charge]` nor the table `[bmad]`.
- `lucifer_short_range.toml` has the beam, the grid and the seed of the example `steady_state`, key for key: `beam.current = 3000`, `beam.n_particle = 8192`, `beam.sig_pz`, `field.grid_n_pts = 256`, `field.seed_power = 5e3` and `field.seed_waist_size = 30e-6`. It adds the lattice `sc_line.bmad`, the switch and the short-range field alone, `nz = 4` and `nphi = 1`, which acts on a beam that the FEL bunches.
- `lucifer_switch_off.toml` differs from `lucifer.toml` in one key, `bmad.csr_and_space_charge_on = false`. The elements still state the method `slice`.

## What the runs show

The plot command writes the summary figure of the run of `lucifer.toml`. In its panel of the beam energy the mean energies of the slices spread symmetrically from zero along the 57 m: the slices of the tail lose energy and those of the head gain it, while the mean energy of the bunch and the energy spread within a slice remain at zero on the scale of the figure. The force is internal to the bunch, so the mean is conserved. The panels of the power show a few femtowatts, which are the rounding of a run without radiation and not light. Each of the three runs of the Gaussian bunch prints a warning that the window of 24 nm, which is six rms lengths, clips the bunch as described. A line of the header that begins with `!` states that nothing starts the radiation, since these runs have neither shot noise nor a seed.

The card `beam energy` of the page gives, for each of the four input files, the span of the mean energies of the slices from head to tail at the exit in the row `span over slices, exit`, with the rows `mean, exit minus start` and `slice spread, exit`. For `lucifer_off.toml` the span and the change of the mean are exactly zero: without space charge the mean energy of every slice is unchanged to the last bit over the line. Relative to the beam energy, the span of `lucifer.toml` is more than twenty times the FEL parameter that the gain length of the example `steady_state` implies, so a bunch of this length does not lase unless the chirp is compensated.

A lattice whose elements state `slice` is run without space charge by the switch alone, with no change of the lattice, and that combination is not refused. The run of `lucifer_switch_off.toml` tracks without space charge, and its rows on the page are those of the control. With the option `--verbose` the run prints a note that the elements state the method while the switch is false.

Two configurations are refused at setup. The method `slice` with neither term configured, `nz = 0` and `longrange = false`, is refused while the switch is on, since the solve would be performed and would return zero. A method other than `slice` on an FEL element, such as `fft_3d`, is refused, since the slices are the bins of the only solve that the tracking of an FEL element has.

The control of the run of `lucifer_short_range.toml` is the example `steady_state`, which has the same beam, grid and seed without space charge. With the short-range field the gain length is longer by a fraction of a percent, and the exit power, which is reached after saturation, is lower by a few percent.

The result that each run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). The card `mode and wide angle` gives the ratio in the rows `outside / inside`. For `lucifer_short_range.toml` the power outside the split angle at the exit is a fraction of a percent of the power inside it, so its exit power is that of the mode. The three runs of the Gaussian bunch have no radiation to compare, and their comparison is made on the energy of the beam.

## Run each term alone

    lucifer lucifer.toml space_charge.nz=0 run.out_root=sc_longrange_only
    lucifer lucifer.toml space_charge.longrange=false run.out_root=sc_shortrange_only

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). The long-range field alone gives the whole span of `lucifer.toml`. The two short-range harmonics alone give none, and that run leaves the energy of every slice unchanged, as the control does. The short-range field acts on the modulation of the density within a slice, and a [quiet start](../../docs/glossary.md#gl-quiet-start) without shot noise and without a seed has none.

## Run a bunch ten times longer

    lucifer lucifer.toml beam.sig_z=4e-8 beam.bunch_charge=1.003345e-12 window.window_length=2.4e-7 run.out_root=sc_long

The three keys scale the rms length, the charge and the window together, so the peak current remains 3 kA and the window has 800 slices. The span falls to about a third. The effect weakens with the length of the bunch and not in proportion to it: a bunch of 4 nm is far shorter than the transverse size of the beam, 20 µm, and the scaling of a line charge does not hold there. The run takes one to two minutes and writes a statistics file of 0.7 GB and a pulse file of 0.5 GB.

## Run the short-range input file without the source filter

    lucifer lucifer_short_range.toml run.source_filter=false run.out_root=short_nofilter

Without the filter the run reports about a quarter of its exit power outside the split angle.

Each of the four runs of the example takes less than fifteen seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/space_charge.md).
