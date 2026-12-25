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
in radius. Each crop is centred on the contour the reference run fitted, and the dashed circle is that
contour's median radius. Rab5 is bright at the start and fades; Rab7 gains over the same
period. The endosome travels as it matures, which is why re-seeding may be needed partway
through.

![Movie](illustration/movie_MAX_Rab5Rab7-1.gif)

The whole recording, 61 frames at about 7 frames per second, with the followed endosome circled.

![Channel intensities](illustration/fig3_intensity.png)

The ring intensities from the reference run in `expected_output/`. Rab5 falls from about 338 to
272 counts and Rab7 rises from about 212 to 266, and the two cross at around frame 51: the
conversion this method is built to measure.

![Contour size and path](illustration/fig4_contour.png)

The contour stays close to 600 nm in radius for the whole recording, and the endosome travels
1.85 µm from first frame to last. **This is an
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
   **JavaScript**, and check the parameter block at the top. Suggested values for this dataset
   (the settings behind the reference run in `expected_output/` are to be confirmed and will be
   recorded here):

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

`expected_output/Polygon Metric.csv` is a real Fiji run on this stack, saved from the *Polygon
Metric* window: 61 rows, one per frame, with the full column set of the plugin build in `lib/`.
Compare your own run against it. In that reference run:

- the contour starts at x = 50.5, y = 48.5, the seed rounded to the plugin's half-pixel grid;
- the median radius stays between 3.8 and 6.4 px, median 5.5 px (605 nm), and never reaches the
  `MIN_MEDIAN_RADIUS` cut-off, so the track is never lost;
- the centroid moves smoothly, 0.77 px per frame on average and never more than 2.4 px, and
  travels 16.8 px (1.85 µm) in all;
- circularity is 0.76 on average, as expected for a ring fitted on 20 rays;
- `AVG Intensity-Green` (Rab5) falls from 338 to 272 counts, `AVG Intensity-Red` (Rab7) rises
  from 212 to 266, and Rab7 passes Rab5 at frame 51;
- in every one of the 61 frames the fitted contour sits on an object brighter than its
  surroundings, by a factor of 1.27 on average and never less than 1.15.

Your own run will not match row for row, because the seeding and any manual corrections are
yours, but the radius, the path and the two intensity trends should agree.

## Provenance

The recording is one of the cells from the study this repository accompanies. It is distributed
here as a maximum-intensity projection, and the raw z-stack is not included.
