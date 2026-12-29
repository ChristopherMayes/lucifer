# Frames: a run as a series along z

This example writes the beam and the field as a series of frames along the line, inside the undulators as well as at the ends of the elements, and writes the reductions of the field into the statistics file. Its input file is a model for a run that is to be drawn or animated, and in which a particle is followed from one position to the next. The example runs in one command:

    lucifer lucifer.toml

The input file runs two segments of the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), helical undulators of 3.99 m resonant at 0.1 nm, with a beam of 5.80 GeV and a uniform current of 3.0 kA. The window is 24 wavelengths long, which is 8 slices of 3 wavelengths.

## The choices of the input file

- `run.track_end = "UND##2"` ends the run at the end of the second undulator segment, at 8.74 m.
- `run.comb_ds_save = 1.0` takes a record of the statistics once the beam has advanced by 1 m beyond the last record, and at every element end ([`run.comb_ds_save`](../../docs/input-reference.md#param-global-comb-ds-save)).
- `run.dump_at_comb = true` writes a frame of the beam and a frame of the field at every record, as `frames-<record>.beam.h5` and `frames-<record>.wf.h5` ([`run.dump_at_comb`](../../docs/input-reference.md#param-global-dump-at-comb)).
- `run.dump_slice_first = 3` and `run.dump_slice_last = 6` cut every frame to four of the eight slices of the window. The dumps at the exit and the reductions remain those of the whole window.
- `run.dump_reduced = true` writes projections of the intensity of the field into the statistics file at every record ([`run.dump_reduced`](../../docs/input-reference.md#param-global-dump-reduced)).
- `run.migrate = true` moves a particle to the slice into which its phase has drifted ([the transfer of a particle](../../docs/migration.md#sec-migration)), so that particles enter and leave the four slices of the frames.

## What the run shows

The number of a frame is the number of its record in the statistics file, counted from one: `frames-000006.beam.h5`, `frames-000006.wf.h5` and the sixth row of `frames.stats.h5`, which has the index 5 in Python, are one position on the line. Half of the frames are inside an undulator, two are at the end of an undulator, three are at the element ends of the break between the segments, and one is at the entrance. The part `storage` of the header states the number of frames and their bytes before the tracking begins, and on the page of the example the row `records` of the card `run` gives the number of records.

Each file states where it was taken, in the attributes of its group `lucifer/frame` ([reading an output file](../../docs/reading-output.md)). `sPosition`, `elementName`, `phi0`, `sliceFirst` and `sliceLast` are on every frame, with `floorPosition` and `floorAngles` in the global coordinates of Bmad. A frame inside an undulator adds `aw`, `ku`, `helical` and `tilt`, from which a reader reconstructs the oscillation that the averaged model does not track.

Every macroparticle has a label, the record `id` of openPMD, which it keeps when migration moves it to a neighboring slice. Over this series a few percent more distinct labels appear in the four slices of the frames than one frame has macroparticles. A label that no longer appears belongs to a particle that has left the range, and the labels join the frames into trajectories.

The reductions are the datasets `xy_intensity`, `slice_x_intensity`, `slice_y_intensity`, `on_axis_field_re` and `on_axis_field_im` of the group `field/x/reduced` of the statistics file. The projections integrate to `power` at every record, so a figure of the run is drawn from them without a field frame. In this run they are several times smaller than the field frames, as the rows `frames` and `reductions` of the part `storage` state. The part `output` of the printout lists every file with its size, and the pulse file is the largest.

## Write the whole window in each frame

    lucifer lucifer.toml run.dump_slice_first=1 run.dump_slice_last=-1 run.out_root=frames-whole

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)), and the two values are the defaults. The frames of the whole window have twice the bytes of the frames of four slices. A window of thousands of slices has a field frame of gigabytes, which the range of slices avoids. The size of a field frame of the window of the example `sase`, of the order of a hundred megabytes, and the effect of compression, which reduces it by less than a third and lengthens the reading, are recorded in [the frame series, measured](../../docs/performance.md#perf-frames).

The run takes under a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/frames.md).
