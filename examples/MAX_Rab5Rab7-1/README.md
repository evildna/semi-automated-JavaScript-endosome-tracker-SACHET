# Example dataset: `MAX_Rab5Rab7-1.tif`

A real two-colour recording of one maturing endosome, provided so that a new user can run
SACHET end to end on data of the kind it was written for. The synthetic stack in
[`../../demo/`](../../demo/) checks an installation against known ground truth; this one shows
what the analysis looks like on a cell.

## The data

| | |
|---|---|
| File | `MAX_Rab5Rab7-1.tif`, 2.7 MB, ImageJ hyperstack |
| Dimensions | 61 frames × 2 channels × 102 × 108 px, 16-bit |
| Pixel size | 110 nm |
| Frame interval | 10.03 s, so 10.0 min in total |
| Projection | maximum-intensity projection of a z-stack (`MAX_` prefix); SACHET works on this single plane |
| Seed | **x = 51, y = 49** on frame 1 |

| Channels | channel 1 = **Rab7**, shown red; channel 2 = **Rab5**, shown green |

The two channels are the late and the early marker of the same endosome, so this recording shows
a Rab5 to Rab7 conversion: Rab5 is bright at the start and fades, Rab7 gains.

## Where to click

![Seed placement](illustration/fig1_seed.png)

Frame 1 with the seed marked, and the same ring magnified. The seed sits in the lumen, inside
the rim that SACHET fits; the ring's radius here is about 5 px, 0.6 µm.

## What happens over the ten minutes

![Time montage](illustration/fig2_montage.png)

Six frames across the movie, each a 4.4 µm crop that follows the endosome. The circle is 0.9 µm
in radius. Rab5 is bright at the start and fades; Rab7 gains over the same period. The endosome also
travels about 1.4 µm, which is why re-seeding may be needed partway through.

![Movie](illustration/movie_MAX_Rab5Rab7-1.gif)

The whole recording, 61 frames at about 7 frames per second, with the followed endosome circled.

![Channel intensities](illustration/fig3_intensity.png)

What the two channels do on this endosome, measured in a plain 0.9 µm disc that follows it and
background-corrected with a surrounding annulus. Rab5 falls from about 121 to 79 counts and Rab7
rises from about 19 to 41, so the balance between them inverts: the conversion this method is
built to measure. **This is an
illustration of what is in the data, not SACHET output**: it uses a disc, not the fitted contour,
and no deconvolution. The numbers behind it are in `illustration/illustration_trace.csv`.

## Running SACHET on it

1. Install the plugin as described in the [top-level README](../../README.md): copy
   `lib/Demo_Plugins-0.1.0-SNAPSHOT.jar` into `Fiji.app/plugins/` and restart Fiji. The plugin's
   Java source is in [`../../plugin/`](../../plugin/) if you would rather build it yourself.
2. Open `MAX_Rab5Rab7-1.tif` in Fiji. It opens as a two-channel composite; leave it on frame 1.
3. Choose the **point tool** and click at **x = 51, y = 49**. Fiji shows the cursor position in
   its status bar, and *Edit ▸ Selection ▸ Specify…* sets the coordinates exactly.
4. Open `scripts/SACHET_Endosome_Tracking.js` through *File ▸ Open*, set the script language to
   **JavaScript**, and check the parameter block at the top. For this dataset:

   | Parameter | Value | Why |
   |---|---|---|
   | `NUM_ANGLES` | 20 | default |
   | `LINE_LENGTH` | 13 | must exceed the ring radius of about 5 px with room to spare |
   | `INTERPOLATION_WIDE` | 20 | default |
   | `OVERSAMPLING` | 10 | default |
   | `USE_DECONVOLUTION` | `true` | default |
   | `PSF_SIGMA` | 1.5 | suits 110 nm pixels |
   | `MIN_MEDIAN_RADIUS` | 2 | default |

5. Press **Run**. The script walks forward from frame 1, fitting a contour to each frame.
6. When it reports a lost track, place a new point on the endosome and press **OK**. Expect this
   to happen once or twice, because the endosome moves and because neighbouring vesicles come
   close to it around the middle of the recording.
7. When the pass finishes, the correction loop opens. Step through any frame whose contour looks
   wrong, place a point and press **OK**; press **Cancel** to finish.
8. Save the *Polygon Metric* table and the *Values* table as CSV.

A full pass with a couple of re-seeds takes a few minutes.

## Checking your result

Your run should show, in the *Polygon Metric* table:

- a median radius of roughly 4 to 6 px throughout, never falling to the `MIN_MEDIAN_RADIUS`
  cut-off except where the track is genuinely lost;
- a contour centroid that moves smoothly, by about 1.4 µm in total from frame 1 to frame 61;
- the Rab5 and Rab7 ring means changing in opposite directions, as in the figure above.

A reference *Polygon Metric* table from a Fiji run on this file is **not yet included**; the
figures here were produced in Python from the raw data. Add it under `expected_output/` once a
run has been made, together with the exact parameter block used, so that others can compare run
for run as they can for the synthetic demo.

## Provenance

The recording is one of the cells from the study this repository accompanies. It is distributed
here as a maximum-intensity projection, and the raw z-stack is not included.
