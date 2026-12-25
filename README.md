# SACHET

**Seeded Adaptive Contour & Hollow Endosome Tracking** — semi-automated tracking of
individual maturing endosomes in two-channel, extended-depth-of-field time-lapse
microscopy, for [ImageJ](https://imagej.net) / [Fiji](https://fiji.sc).

SACHET fits a closed contour to the *rim* of a hollow, ring-shaped organelle rather
than to an intensity centroid, and reports per-frame shape descriptors together with
the mean intensity of each channel within the contour ring. It is intended for
endosomes whose two labels change intensity in antiphase during maturation
(for example a Rab5 → Rab7a switch), where centroid-based particle trackers lose the
object as its labelling inverts.

[![SACHET overview](media/SACHET_overview.gif)](media/SACHET_overview.mp4)

The whole cell, one endosome, the tracking running in Fiji, and the curve fit.
Click the animation for the full-resolution movie
([`media/SACHET_overview.mp4`](media/SACHET_overview.mp4), 38 s, 1080 x 1080).

---

## How it works

For each frame, starting from a user-placed seed point:

1. **Channel fusion** — the two channels are summed, so the object stays detectable
   regardless of which label currently dominates.
2. **Amplitude estimation** (optional) — a minimum-error deconvolution restricted to a
   circular region around the seed sharpens the rim against a Gaussian PSF model.
3. **Radial edge detection** — `num_angles` line profiles are cast outward from the
   seed; the first local maximum along each profile locates the rim, and the points are
   connected into a closed contour (plus its convex hull).
4. **Continuity check** — a contour whose median radius falls below `MIN_MEDIAN_RADIUS`
   is treated as a lost track; the operator is prompted for a new seed and that frame is
   retried.
5. **Measurement** — shape descriptors go to the *Polygon Metric* results table, and each
   channel's mean intensity is measured over the grow/shrink ring around the contour.
6. **Propagation** — the fitted centroid becomes the seed for the next frame.

After the pass, an interactive loop lets the operator re-fit any individual frame; the
corrected measurement is spliced back into the correct row of the table.

## Requirements

* Fiji / ImageJ 1.x with a Java 8 or later runtime.
* The SACHET contour plugin (`lib/Demo_Plugins-0.1.0-SNAPSHOT.jar`), which supplies
  `com.mycompany.lineinterpolate.PolarLines` and
  `com.mycompany.bayesian.MinimumErrorSolver`. Its Java source is in `plugin/`; the jar in
  `lib/` is the build that produced the published measurements. To build the plugin
  yourself, see [plugin/README.md](plugin/README.md) — JDK 8, Maven, and ImageJ 1.50i as
  the only dependency.

## Installation

Copy the plugin jar into your Fiji installation and restart:

```bash
cp lib/Demo_Plugins-0.1.0-SNAPSHOT.jar /Applications/Fiji.app/plugins/
```

The plugin's own entry points then appear under **Plugins > Demo Plugins**. The tracking
script does not use that menu — it calls the classes directly.

## Usage

1. Open a two-channel time series and, if the acquisition is a z-stack, produce the
   extended-focus projection first. SACHET operates on a single z position.
2. Navigate to the frame where tracking should begin and select the endosome with the
   **point tool** (a single-point ROI).
3. Open `scripts/SACHET_Endosome_Tracking.js` in **File > New > Script**, set the
   language to **JavaScript**, and press **Run**.
4. When the track is lost, place a new point on the endosome and press **OK**; press
   **Cancel** to stop early.
5. When the pass finishes, correct any frame by navigating to it, placing a point and
   pressing **OK**. Press **Cancel** to finish.

Outputs: the *Polygon Metric* table (save as CSV), a contour overlay on the input stack,
and a two-channel intensity-versus-frame plot.

## Parameters

All parameters are set in one block at the top of the script and are written into
ImageJ `Prefs` before the plugin reads them, so a run is fully specified by that block.
Set `APPLY_PARAMETERS = false` to use the values last entered in the plugin's dialogs.

| Parameter | Default | Meaning |
|---|---|---|
| `NUM_ANGLES` | 20 | radial line profiles per contour |
| `LINE_LENGTH` | 10 | px; radial search length from the seed |
| `INTERPOLATION_WIDE` | 20 | px; line-profile integration width |
| `OVERSAMPLING` | 10 | sub-pixel samples per pixel along a profile |
| `USE_DECONVOLUTION` | `true` | apply the minimum-error amplitude estimate |
| `PSF_SIGMA` | 1.5 | px; Gaussian PSF sigma; match to the blob size |
| `CHANNEL_A` / `CHANNEL_B` | 1 / 2 | reported as "Red" / "Green" |
| `MIN_MEDIAN_RADIUS` | 2 | px; contours smaller than this end the track |

`LINE_LENGTH` should exceed the expected endosome radius; the deconvolution search
region is sized as `LINE_LENGTH + 1`. `PSF_SIGMA` is the dominant tuning parameter for
rim sharpness.

## Output columns

The *Polygon Metric* table carries the plugin's descriptors for the fitted contour and,
suffixed `-Hull`, the same descriptors for its convex hull:

`Area`, `Perimeter`, `Circirularity`, `X Centroid`, `Y Centroid`, `XM Contour`,
`YM Contour`, `Ring Area`, `Intensity Sum`, `Mean Radius`, `Median Radius`,
`MAX Int@Contour`, `XC@MAX Int`, `YC@MAX Int`

plus `channel`, `frame`, `z slice`, and the script's own `AVG Intensity-Red` and
`AVG Intensity-Green` (intensity sum divided by the grow/shrink ring area).

Several column names contain spelling errors (`Circirularity`) that are compiled into
the plugin API; they are preserved so that existing analysis scripts keep working.

## Demo / test dataset

`demo/` holds a synthetic two-channel hollow-endosome time series with known ground truth, so an
installation can be verified without any real data:

| File | Content |
|---|---|
| `demo/A_snr08.tif` | 100 frames x 2 channels, 96 x 96 px, ring radius 6 px, per-pixel SNR 8 (Rab5-like / Rab7-like antiphase kinetics) |
| `demo/A_snr08_truth.csv` | per-frame ground truth (centre, radius, model amplitudes) |
| `demo/expected_output/` | the SACHET output for this stack: `Polygon Metric.csv`, `Values.csv`, `RoiSet.zip`, `_params.txt`, `score_vs_truth.csv` |
| `demo/make_benchmark.py` | generator for further synthetic series (other SNR, radius, kinetics) |
| `demo/score_sachet.py` | scores a run against the ground truth |

1. Open `demo/A_snr08.tif` in Fiji.
2. On frame 1, place a point ROI inside the ring lumen (seed at about x = 46.9, y = 48.6).
3. Open `scripts/SACHET_Endosome_Tracking.js` (File > Open, language JavaScript), set
   `PSF_SIGMA = 1.5` and `LINE_LENGTH >= 13`, and press **Run**.
4. Compare the *Polygon Metric* and *Values* tables with `demo/expected_output/`, or run
   `python demo/score_sachet.py` (needs numpy, scipy, matplotlib, tifffile).

The demo data are synthetic; no experimental images are distributed in this repository.

## Overview movie

The animation at the top of this page is a reduced version of
[`media/SACHET_overview.mp4`](media/SACHET_overview.mp4), the 38-second overview in full
resolution with sharper text. See [media/README.md](media/README.md).

## Example dataset (real data)

`examples/Rab5Rab7/` holds a real two-colour recording of one maturing endosome, 61 frames
at 10.03 s and 110 nm pixels, with the seed coordinates, a movie, illustrated step-by-step
instructions and the parameter values to use. See
[examples/Rab5Rab7/README.md](examples/Rab5Rab7/README.md). The synthetic stack in
`demo/` remains the installation check with known ground truth.

## SACHET Pipeline (whole-cell candidates)

`pipeline/` contains the five-step Fiji workflow (candidate finding with TrackMate, pre-runs, review,
export, detailed SACHET analysis). See `pipeline/README.md` and `pipeline/docs/USER_GUIDE.md`.
`integration_width_v1.1/` holds script v1.1 and the 20 vs 2 pixel integration-width comparison.

## Tests

`test/equivalence_test.js` runs the original and the refactored script side by side
against stubbed ImageJ and plugin classes and asserts that they agree. From the
repository root:

```bash
/System/Library/Frameworks/JavaScriptCore.framework/Versions/A/Helpers/jsc \
    test/equivalence_test.js
```

This covers control flow and bookkeeping, not the contour fitting itself — for that see
[docs/VALIDATION.md](docs/VALIDATION.md). See [test/README.md](test/README.md).

## Repository layout

```
scripts/               the tracking script (the entry point)
lib/                   the compiled contour plugin
plugin/                the plugin's Java source, pom.xml and plugins.config (see plugin/README.md)
original/              the 2017-12-18 script, unmodified, for provenance
test/                  original-vs-refactored equivalence test
demo/                  synthetic test dataset, ground truth, expected output, generator, scorer
examples/              real example recording with movie and illustrated instructions
media/                 overview movie of the method
pipeline/              SACHET Pipeline v1.0.1 for Fiji (five scripts, presets, docs)
integration_width_v1.1/  script v1.1 and the integration-width comparison
docs/                  known issues, refactoring record, validation procedure
```

## Licence

MIT; see [LICENSE](LICENSE). Note that the recovered plugin's `pom.xml` still declares
"Simplified BSD License"; the authors are reconciling the two.
