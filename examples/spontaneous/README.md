# Spontaneous emission on Bmad's own switches

The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_damping_only.toml
    python -m lucifer.plot spontaneous.stats.h5

This is undulator radiation the FEL model does not account for, applied inside FEL elements under Bmad's own global switches. `bmad.radiation_damping_on` subtracts the classical rate from every particle. `bmad.radiation_fluctuations_on` adds the quantum kick, drawn once per beamlet because the quiet start cancels within a beamlet. There is no separate FEL-side switch and no separate FEL-side default. These are the same two switches Tao exposes, off unless the input turns them on ([the input reference](../../docs/input-reference.md)).

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

Both input files are the `../steady_state` input file plus the switches, so that run is the control and the difference is the radiation.

The plot shows it in the beam-energy panel, where the mean falls in a straight line from the first meter. Over the first 20 m the FEL has amplified the seed to only a few MW and has extracted nothing measurable, so that slope is the radiation and nothing else. Fitting it there is the measurement:

| run | d\<E\>/ds per metre of undulator | against the analytic rate |
|---|---|---|
| `lucifer_damping_only.toml` | -0.03073 m_e c^2 | 100.4% |
| `lucifer.toml`, both switches | -0.03053 m_e c^2 | 99.7% |
| `../steady_state`, neither switch | -0.00006 m_e c^2 | 0.19% |

The classical rate `(2/3) r_e gamma^2 k_u^2 a_w^2` is 0.030616 m_e c^2 per metre of undulator at these parameters, and the damping run reproduces it to 0.4%. The last row is the control. With both switches off the same fit finds a fifth of a percent of that rate, which is the FEL's own start-up extraction and not radiation. Over the whole line the analytic loss is 1.47 m_e c^2 across 47.88 m of undulator. By then the FEL is extracting far more than radiation is, so the pre-gain slope is where the two can be told apart.

The validation suite makes the same comparison without any FEL model, tracking the undulator with Bmad's own `runge_kutta`, and reproduces the analytic rate to 1.0e-4 ([validation](../../docs/validation.md), the spontaneous-emission section). That check also measures what the averaged FEL mode does not do. Its field gains `2S` while the particles are kicked by `E`, so the `|S|^2` part of the field energy is created rather than taken from the beam. Genesis 1.3 Version 4 (Genesis4) carries an optional `&sponrad` module for the same reason, off by default.

Fluctuations barely move the exit numbers here, because at 1 Angstrom the quantum kick is small against the slice energy spread the beam starts with and the several times larger spread the FEL itself drives by saturation. Fluctuations are refused together with slice migration, since one draw per beamlet and a pass that regroups beamlets cannot both be right.

The run reports the split between the mode and the wide-angle emission of the point beamlets. That emission comes from macroparticles that occupy one grid point each, and no real beam radiates it ([SASE convergence](../../docs/startup-noise.md)). At the mode peak and at the exit the power outside the split angle is a small fraction of the power inside it, so the exit power is the mode. With the filter off the same input file reports about half of its exit power as that emission. The damping and fluctuation measurements are made on the beam's energy, which the split does not touch. The measured quantities of both input files, the energy spreads and the ratios among them, are in the table below.

Each run takes about five seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/spontaneous.md).
