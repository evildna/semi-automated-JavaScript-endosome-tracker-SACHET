# SACHET Pipeline for Fiji — User Guide (v1.0, 27 Sep 2026)

This guide covers installation, the five scripts, the microscope presets, how to read the review card, the output
files, headless use, troubleshooting and known limitations. It ends with a **first-session checklist** for the
interactive steps, which have not yet been run on a display. File formats are specified in [FORMATS.md](FORMATS.md),
and more detail on stages 2, 3 and 5 is in [REVIEW_AND_SACHET.md](REVIEW_AND_SACHET.md).
All numbers quoted here come from the test reports in `test/` of the development folder. The test outputs are not
part of the distributed zip; the example images are copied into `docs/images/`.

---

## 0. What the pipeline is for

SACHET measures molecular events on the membrane of **one endosome at a time**. It fits a contour to the endosome
membrane in every frame, reads Rab5 and Rab7 only on that membrane, and fits arctan transitions to get τ, the midpoints
t0 and the Rab5→Rab7 lag. It is a **mid/low-throughput, high-resolution** tool, not a high-throughput screen.

Finding the events is the hard part. In a crowded cell most tracks that look like a conversion are identity switches
between neighbouring endosomes, puncta too small to show a lumen, or noise. The pipeline therefore splits the work into
three parts:

1. **Automated finding** (script 1). A population tracker (TrackMate) follows every endosome in the whole cell and
   proposes candidates by rule.
2. **Human review** (scripts 2–3). SACHET is pre-run on every candidate, and a person decides on each one from a
   decision card.
3. **SACHET measurement** (scripts 4–5). Only accepted, isolated events are exported and measured interactively.

**Expect to reject most candidates.** In the tests, none of the 7 Airyscan candidates looked like a clean conversion
on its card, and none of the 19 DeltaVision candidates was a resolvable ring that SACHET could measure (section 11). This rejection rate reflects how hard these events are to
identify in crowded vesicular trafficking. It is the reason a person makes the final call.

---

## 1. Requirements

| Component | Required? | Notes |
|---|---|---|
| Fiji with TrackMate | yes | Tested: ImageJ 1.54p, TrackMate 7.14.0, Jython 2.7.4, Nashorn 15.6 (JavaScript), macOS arm64. TrackMate ships with stock Fiji. |
| `Demo_Plugins-0.1.0-SNAPSHOT.jar` (SACHET contour plugin: `com.mycompany.lineinterpolate.PolarLines`, `com.mycompany.bayesian.MinimumErrorSolver`) | yes (scripts 2, 5 and the `.js`) | Copy into `Fiji.app/plugins/`. **Binary-only at present; its source code is being located.** In the development tree it is at `Benchmark_deformation/lib/Demo_Plugins-0.1.0-SNAPSHOT.jar`. |
| TrackMate-Cellpose + a Python/conda environment with `cellpose` | optional | Alternative detector for script 1. **Untested**: it was not installed on the test machine, and only the "not installed" error message was exercised. |
| External Python | no | Everything runs inside Fiji (Jython + JavaScript). |
| RAM | 8 GB heap recommended | Tests used `--heap 8g`. Script 1 on a whole Airyscan cell (342 × 375 × 10 z × 60 t × 2 c) took ≤ 30 s wall time. |

---

## 2. Installation

1. Install or update Fiji (*Help ▸ Update…*). TrackMate is included.
2. Copy `Demo_Plugins-0.1.0-SNAPSHOT.jar` into `Fiji.app/plugins/`.
3. Create the folder `Fiji.app/scripts/Plugins/SACHET/` and copy **all files of `scripts/`** into it:
   `SACHET_1_Find_Candidates.py`, `SACHET_2_PreRun_SACHET.py`, `SACHET_3_Review_Candidates.py`,
   `SACHET_4_Export_Events.py`, `SACHET_5_Detailed_SACHET.py`, `SACHET_Endosome_Tracking_pipeline.js`,
   `sachet_run_lib.py`. They **must sit in the same folder**, because scripts 2, 3 and 5 load the library and the `.js`
   from there. As an alternative, start Fiji with `-Dsachet.dir=<folder with the scripts>`.
4. Copy `presets/presets.json` to `Fiji.app/scripts/Plugins/SACHET/presets.json`. Script 1 also looks in
   `Fiji.app/scripts/Plugins/SACHET/presets/presets.json`, or you can point its *presets.json* field at any copy.
   To make your own preset, edit a copy of the file.
5. Restart Fiji. The commands appear under **Plugins ▸ SACHET** (e.g. *SACHET 1 Find Candidates*).
   `sachet_run_lib` also appears in the menu; it is a library, and running it does nothing useful.
6. Optional (untested): *Help ▸ Update… ▸ Manage update sites ▸ TrackMate-Cellpose*, restart, and create a Python
   environment with `pip install cellpose`. In script 1 you then give the path to that environment's `python`.

---

## 3. Choosing a preset (microscope type)

A preset fixes preprocessing, detection, read-out and the SACHET settings for one kind of data. Pick it in script 1;
all later scripts read it from `run_log.json`.

| | `camera` (spinning disk / widefield camera, not deconvolved) | `deconvolved_widefield` (DeltaVision etc.) | `airyscan` (Zeiss Airyscan, processed) |
|---|---|---|---|
| Detection mode | spot | spot | **ring** |
| Smoothing | none | none | **Gaussian σ 1.5 px on every raw plane** (42.6 nm grid) |
| Projection | none (single plane / pre-projected) | z maximum | z maximum |
| Binning | auto (object radius → ≈ 5 px) | to ≈ 129 nm (`target`) | **3 × 3 sum** (→ 127.7 nm) |
| Detection PSF σ | from 0.16 µm (`auto`) — *measure on your data* | 1.25 px (161 nm) | 1.49 px (190 nm) |
| TrackMate LoG radius | 0.4 µm | 0.4 µm | 0.45 µm on the ring-filled image |
| Quality threshold | Otsu | Otsu | Otsu on log(quality) (`otsu_log`) |
| Linking / gap closing | 0.4 µm / 0.8 µm, 2 frames | 0.4 µm / 0.8 µm, 2 frames | 0.9 µm / 1.8 µm, 3 frames |
| Read-out | disc + local annulus background (0.3–0.8 µm) | same | ring band ±2 px around the measured ring radius; annulus outside the band |
| Ring-resolvable (else PUNCTUM) | radius ≥ 3 σ_PSF | radius ≥ 3 σ_PSF | ring radius ≥ 2 σ_PSF |
| **SACHET PSF_SIGMA** | = detection PSF | 1.25 px | **2.0 px** |
| **SACHET LINE_LENGTH minimum** | 13 px | 13 px | **16 px** |

Notes:
- **Ring mode** is for resolved hollow rings. The summed channels are correlated with ring templates of radius
  0.38/0.51/0.64 µm, which gives a Hough-like map with a blob at each ring centre, and TrackMate LoG runs on that map.
  Without this step the LoG maximum of an unfilled ring sits on the ring wall, about 4 px from the centre. The ring
  radius is then measured along 20 rays, and Rab5/Rab7 are read on the band only, not in the lumen.
- **Spot mode** is for puncta. The DeltaVision spot-mode output reproduces the Python prototype exactly (19/19
  candidates, identical tracks).
- LINE_LENGTH written to `seeds.csv` = max(minimum, ⌈1.4 R + 4⌉), with R the object radius in px. Large Airyscan rings
  (R ≈ 7 px) need LINE_LENGTH ≥ 16 and PSF_SIGMA 2.0. On one test event (the Airyscan prototype candidate A002) the rule values
  (LINE_LENGTH 14–15, PSF 1.49) tracked only 4–9 frames, whereas LINE_LENGTH 16 with PSF_SIGMA 2.0 tracked all 28 frames
  (one event; provisional).
- The `camera` preset is a generic starting point that has not been tested on camera data. Measure σ_PSF on isolated
  puncta and set `psf_sigma_um` before you trust the PUNCTUM flag.
- The candidate rules (amplitude ≥ 3 × residual SD, R² ≥ 0.5 for both fits, |Δ red fraction| ≥ 0.3, ≥ 8 frames) are the
  same in all presets.

---

## 4. Step-by-step use

The run folder chosen in script 1 holds everything; every later script only asks for that folder. Each script adds
a key to `run_log.json` with its parameters, counts and runtimes. **Frames are 1-based in dialogs and on cards (as
on the ImageJ slider) and 0-based in every CSV file.**

### 4.1 Script 1 — Find Candidates (whole cell)

*Plugins ▸ SACHET ▸ SACHET 1 Find Candidates*. In the dialog, a value of 0, −1 or `preset` means "use the preset
value".

| Field | Meaning |
|---|---|
| Input image | Any Bio-Formats file (TIFF, DeltaVision `.dv`/`_R3D_D3D`, CZI…) with ≥ 2 channels and T > 1 |
| Use the currently open image | Takes the front image instead of the file |
| Output (run) folder | Use a new, empty folder per image |
| Microscope preset | `deconvolved_widefield`, `airyscan`, `camera` (section 3) |
| presets.json | Empty = the copy in `Fiji.app/scripts/Plugins/SACHET/` |
| Rab5 / Rab7 channel (0-based) | Channel indices in the raw file. The pipeline always writes C0 = Rab5, C1 = Rab7 |
| Projection | `preset`, `mip`, `bestfocus3` (per-pixel best-focus ±1 slice), `none` |
| Detector | `LoG` (default, tested) or `Cellpose` (untested; needs TrackMate-Cellpose) |
| Detection mode | `preset`, `spot` (puncta) or `ring` (hollow rings) |
| Cellpose python | Path to `python` of the cellpose environment (Cellpose only) |
| Object radius (µm) | LoG radius. In ring mode this is the ring radius |
| Quality threshold | `preset`, `otsu`, or a number |
| Linking max distance (× radius), Max frame gap | TrackMate linking / gap closing |
| Min track frames | Default 8 |
| k (amplitude ≥ k × residual SD), Min R², Min \|Δ red fraction\| | Candidate rules: defaults 3, 0.5, 0.3 |
| Frame interval (s), Raw pixel size (µm) | 0 = from metadata. Check them in `run_log.json` |
| Write provisional pre-run crops | Keep ticked; script 2 needs them |
| Threads | 0 = all cores |

The script writes `run_log.json`, `analysis_image.tif` (preprocessed, 2-channel), `detection_image.tif`,
`tracks.csv` (every tracked detection with Rab5/Rab7 mean, background, net), `candidates.csv` (with fits, flags,
crop box and seed), `candidates_map.png/.tif` and `prerun_crops/` (one crop per candidate + `seeds.csv`).

The **candidates map** shows the whole field (time maximum projection, Rab5 magenta, Rab7 green) with numbered crop
boxes. Partial events (touching the start or end of the recording) are drawn in red-orange:

![Candidates map, Airyscan Cell1-2-Z (ring mode): 1 candidate among 389 tracks](images/candidates_map_Cell1-2-Z_airyscan.png)

![Candidates map, DeltaVision Cell2 (spot mode): 19 candidates, 5 partial](images/candidates_map_Cell2_DV.png)

Typical runtime: 3–24 s per Airyscan cell and 29 s for the DeltaVision cell (480 × 480, 12 z, 31 t), plus about 6 s
for Fiji start-up. Most of the time goes to the arctan fits of every track (58–77 %).

### 4.2 Script 2 — PreRun SACHET (unattended)

| Field | Meaning |
|---|---|
| Run folder | The folder of script 1 |
| Mode | `unattended` (default: the track ends at the first lost frame) or `unattended_auto_reseed` (a lost frame is skipped and the next one is re-seeded at the last good centre; stops after 10 consecutive losses) |
| Only these candidate ids | e.g. `C001,C004`. Empty = all |
| Re-run candidates that already have a pre-run | Otherwise only re-summarised (resume) |

The script writes `sachet_prerun/<id>/` (SACHET tables, `contours.csv`, `RoiSet.zip`, `trace.png`) and
`sachet_prerun/prerun_summary.csv`, which gives `tracked_fraction`, `lost_at_frame` and centroid steps. It takes about
0.05–0.6 s per candidate. The pre-run is evidence for the review, not a result: on small objects its outcome depends on
the seed position to within ±0.5 px (section 9).

### 4.3 Script 3 — Review Candidates (decision card)

| Field | Meaning |
|---|---|
| Run folder | After scripts 1 and 2 |
| Reviewer (initials) | Written to every decision row |
| Render cards only | Writes all cards to `review/cards/` without windows (headless OK). Use it for figures or to look at cards before reviewing |
| Also re-render decided candidates | (render only) |
| Max frames per montage row | 16 (6–30) |

For each candidate, sorted by score, three windows open:
1. **The card** (image window; see section 5 for how to read it).
2. **SACHET adjust**: the analysis image at the seed frame with the crop box as a rectangle ROI.
3. **A non-blocking dialog** with:
   - *accept / reject / unsure* and a *comment*;
   - *Use the adjusted box / seed / frames*: move the rectangle, or press **Toggle box / seed ROI** to get the seed
     point, go to the seed frame (the first frame SACHET should track) and drag the point onto the **lumen** (the
     centre of the ring). First and last frame can be edited;
   - **Save & next**, **Back**, **Stop & save**;
   - **Add missed event…**: go to the first frame of an endosome that script 1 missed, click its lumen with the point
     tool and give the last frame (optionally padding and box size). This creates a row `M001…` with decision
     `added`.

`review/review_decisions.csv` is rewritten after **every** decision. When you run script 3 again it resumes at the
first undecided candidate. `review_seconds` records how long each card was open, summed over revisits.

### 4.4 Script 4 — Export Events

| Field | Meaning |
|---|---|
| Run folder | |
| Also export 'unsure' | Default off |
| Also write raw-resolution events (`events_raw/`) | Default on |
| Raw events: apply the preset Gaussian | Default off (native, unsmoothed pixels) |
| Decisions file | Empty = `review/review_decisions.csv` |
| Events folder name | Default `events` → `events/` and `events_raw/` |
| Raw image | Empty = the input path in `run_log.json`. Set it if the raw file has moved |

Exported: `accept` and `added` rows, plus `unsure` if ticked. If a candidate appears twice, the last row wins.
- `events/<id>.tif` is the SACHET-ready crop on the analysis grid, and `events/seeds.csv` holds the seed in crop
  coordinates with LINE_LENGTH, PSF_SIGMA and NUM_ANGLES.
- `events_raw/<id>.tif` is the same box on the native raw grid (e.g. 141 × 141 px at 42.6 nm for Airyscan), and
  `events_raw/mapping.csv` holds the box mapping.
- **Seed choice**, in order: (1) your edited or added seed; (2) the centre of the SACHET pre-run contour on the first
  tracked frame; (3) the detector position. The choice is logged in `events/export_log.csv` (`seed_source`).
- Export takes 0.1–0.5 s.

### 4.5 Script 5 — Detailed SACHET

| Field | Meaning |
|---|---|
| Run folder | |
| Mode | `interactive` (default, the intended use), `unattended`, `unattended_auto_reseed` |
| Only these event ids | Empty = all |
| Re-run events that already have a result | Otherwise resumed |
| Seeds table | Empty = `events/seeds.csv` |

In **interactive** mode each event opens in turn and SACHET behaves like the public script:
- When the contour is lost, it asks *"Pick a point to continue"*. Click the lumen and press OK, or press Cancel to end
  the track.
- After tracking, it offers frame-by-frame correction: go to a frame, place a point and press OK; press Cancel when
  done.

Every re-seed and correction is logged in `reseeds.csv`. The outputs are:
- `sachet/<id>/`: SACHET tables, `contours.csv`, `RoiSet.zip` (open it in the ROI Manager over `events/<id>.tif`) and
  `trace.png`;
- `sachet/sachet_summary.csv`: frames tracked, re-seeds, τ, t0, R² per channel, lag = t0,Rab7 − t0,Rab5, median
  radius;
- `sachet/results_combined.csv`: the summary joined with the review decision, the stage-1 values (`s1_*`) and the
  pre-run values (`prerun_*`).

t0 is given in recording time, so it is comparable with `candidates.csv`.

![Stage-5 SACHET trace (unattended), Airyscan Cell1-2-Z C001: Rab5 falls (R² 0.95), Rab7 does not rise on the contour](images/stage5_trace_Cell1-2-Z_C001.png)

The arctan model used everywhere is y = a + A·[0.5 ∓ arctan((t − t0)/τ)/π] (− for Rab5, + for Rab7). It is fitted
with ImageJ CurveFitter using 15 starts and bounded parameters. **τ = 0.3 Δt is the lower bound, i.e. a step.**

### 4.6 The SACHET script on its own

*Plugins ▸ SACHET ▸ SACHET Endosome Tracking pipeline* runs the corrected SACHET on the front image. It uses the point
ROI and current frame by default, or a path, seed, LINE_LENGTH, PSF_SIGMA and NUM_ANGLES given in the dialog. It is the
public script with one bug fix: the ring-mean normalisation now divides the intensity sum by the matching pixel count.
The public script read the area before computing the sum, which inflated intensities by about 1.2× and added
frame-to-frame jitter. The contour algorithm itself is unchanged. It was checked headless to reproduce the validated
batch scripts exactly on two benchmark stacks (0 nm centre difference; median centre error 15.2 nm against the
synthetic truth).

---

## 5. Reading the decision card

![Example card — the closest to "accept-looking" (Airyscan Cell1-2-Z C001)](images/example_accept_looking_Cell1-2-Z_C001.png)

| Region | Content |
|---|---|
| Top left, **where it is** | Whole field at the middle frame (Rab5 magenta, Rab7 green), crop box (yellow), detector track (yellow line), SACHET centroid path (cyan), scale bar |
| Top right, **text** | File, preset, pixel size, frame interval; track id and frames; detector vs SACHET contour radius; stage-1 score, R² and midpoints; **SACHET pre-run** (tracked X/Y frames, lost at frame…, τ, lag, R²); **FLAGS** (red); the three **DECIDE** questions |
| Middle, **montage** | Rows Rab5 / Rab7 / merge, up to 16 frames sampled evenly. Contrast is fixed per channel. **Solid cyan = SACHET contour**; dashed yellow circle = detector radius (+ = centre); orange `not detected` = no detector spot; `SACHET lost` = no contour. The frames at the fitted Rab5 / Rab7 midpoints are framed magenta / green |
| (a) **traces** | SACHET membrane Rab5 (magenta) and Rab7 (green), min–max normalised, with arctan fits (bold); detector traces faint. Rab5 should fall and Rab7 should rise |
| (b) **identity** | SACHET centroid step per frame. Red circle = step > half the median radius, i.e. a possible jump to a neighbour |
| (c) **size** | SACHET contour radius over time (detector radius faint). A jump plus a size change at a midpoint most likely means a different endosome |

When SACHET tracked nothing, panels (a)–(c) show the detector traces instead, and the card says "detector fits".

More examples:

![SACHET DRIFT + jump: SACHET "tracks" 13/13 frames but locked onto a neighbouring large ring (contour 1034 nm vs detector 271 nm)](images/example_drift_jump_Cell1-1-Z_C001.png)

![PUNCTUM: a filled blob (radius 128 nm); SACHET finds no contour (0/22). Not SACHET-suitable](images/example_punctum_Cell1-5-Z_C001_A003.png)

![Pre-run failure: SACHET lost at the seed frame (0/60) on a small object; detector traces alone suggest a transition](images/example_prerun_failure_Cell2-2-Z_C002_A001.png)

All seven Airyscan test cards at a glance:

![Contact sheet of the 7 Airyscan candidate cards](images/contact_overview_airyscan_small.png)

### 5.1 Recommended decision rules

Answer the three questions on the card:

1. **Same endosome in every frame?** Look at the montage and panels (b) and (c). There should be no jump to a
   neighbour and no sudden size change at a midpoint.
2. **On that endosome, does Rab5 fall AND Rab7 rise?** Judge the montage rows first, then panel (a).
3. **A ring with a hollow lumen (SACHET-suitable), or a punctum?**

Then decide:

- **Accept** only if 1 and 2 are clearly yes **and** 3 is ring. If the cyan contour is on the wrong object or starts
  late, correct the seed or box before accepting.
- **Reject** if 1 or 2 is no. If 1 and 2 are yes but 3 is no, also reject and write `punctum` in the comment:
  SACHET cannot measure a punctum. Use `unsure` + `punctum` only if you want to keep the event for a detector-based
  count.
- **Unsure** is for real ambiguity. Unsure events are only exported with *Also export 'unsure'*.
- **A failed pre-run is not a rejection reason by itself.** The pre-run is unattended and seed-sensitive, so judge the
  montage. If it is a good ring, move the seed onto the lumen and accept; stage 5 lets you re-seed.
- **A successful pre-run is not an acceptance reason by itself.** Check `SACHET DRIFT` and panel (b).
- **Add missed events.** If you see a clear conversion that script 1 missed (for example a neighbouring ring in the
  context panel), add it with *Add missed event…*.
- Write a short comment for every decision (e.g. `identity switch fr 45`, `Rab7 flat`, `punctum`). The comments
  document the rejection reasons for the paper.

### 5.2 What the flags mean

| Flag | Set by | Meaning / what to check |
|---|---|---|
| `STEP-LIKE` | script 1 | A fitted transition has τ at its lower bound (≤ 0.31 frames), i.e. it is a step. Often an **identity switch**, where the tracker jumped to a different endosome. Check panels (b) and (c) at the midpoint |
| `JUMP-AT-MIDPOINT` | script 1 | The detector centre moved > 3 px between the two detections that bracket a fitted midpoint, so the "transition" may be a different endosome |
| `RAB7-BEFORE-RAB5` | script 1 | The Rab7 midpoint comes before the Rab5 midpoint (dt0 < 0). This is atypical for maturation; accept only if the montage clearly supports it |
| `PARTIAL` | script 1 | The track touches the first or last frame of the recording, so the event may be truncated and a midpoint may lie outside the data |
| `PUNCTUM` | script 1 | Not ring-resolvable: radius < 3 σ_PSF (spot mode) or ring radius < 2 σ_PSF (ring mode). SACHET needs a ring with a lumen |
| `SACHET pre-run failed` | card | SACHET tracked < 80 % of the frames after the seed. Look at where it was lost (`SACHET lost` in the montage) |
| `NO SACHET PRE-RUN` | card | Script 2 was not run for this candidate; the card is detector-only |
| `SACHET DRIFT` | card | The SACHET centre was > 1 detector radius from the detector position in > 20 % of the shared frames. SACHET may have moved to a neighbour even if it "tracked" every frame |
| `SACHET Rab5/Rab7 trace: no clean transition` | card | SACHET fit R² < 0.5 in that channel |
| midpoint outside the shown frames | card | The fitted midpoint lies outside the crop frames, so the montage cannot show it |

**Caution with flat fits.** When R² ≈ 0, the fitted τ, t0 and lag are arbitrary: the curve is flat and those
parameters are undetermined. Different fits of the same flat trace can return very different values. For example,
the card of Cell1-2-Z C001 prints τ Rab7 1712 s and lag +1005 s, whereas `prerun_summary.csv` gives 12.8 s and
−696 s. Ignore τ, t0 and lag when R² < 0.5.

---

## 6. Output folders and files

```
<run>/
  run_log.json               parameters, preset, pixel sizes, frame interval, counts, runtimes (one key per stage)
  analysis_image.tif         preprocessed 2-channel image used by all later stages (C0 Rab5, C1 Rab7)
  detection_image.tif        image TrackMate saw (ring-filled in ring mode)
  tracks.csv                 every tracked detection: position, radius, Rab5/Rab7 mean, background, net
  candidates.csv             candidates with fits, flags, crop box, seed
  candidates_map.png / .tif  whole-field overview with numbered boxes
  prerun_crops/              <id>.tif + seeds.csv for every candidate
  sachet_prerun/             <id>/ SACHET outputs + prerun_summary.csv, prerun_log.json
  review/                    review_decisions.csv, cards/<id>.png, cards_index.csv
  events/                    <id>.tif (analysis grid, SACHET-ready), seeds.csv, export_log.csv
  events_raw/                <id>.tif (native raw grid), mapping.csv
  sachet/                    <id>/ (Polygon Metric.csv, Values.csv, contours.csv, RoiSet.zip, params.txt,
                             reseeds.csv, trace.png), sachet_summary.csv, results_combined.csv, sachet_log.json
```

Column definitions, coordinate conventions and the analysis ↔ raw mapping are specified in [FORMATS.md](FORMATS.md),
which is binding for all scripts.

---

## 7. Headless and batch use

Every script can run from the command line with its `#@` parameters given as `key=value` pairs.
macOS example (jaunch launcher, tested). Do **not** pass `--headless` to this launcher; use the JVM property and give
an explicit heap. If the contour jar is not in `Fiji.app/plugins/`, add `--class-path <path>/Demo_Plugins-0.1.0-SNAPSHOT.jar`.

```bash
F="/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64"
S="/Applications/Fiji/Fiji.app/scripts/Plugins/SACHET"
RUN=/path/to/run_Cell1-2-Z
JVM="--heap 8g -Djava.awt.headless=true -Dsachet.dir=$S"

"$F" $JVM --run "$S/SACHET_1_Find_Candidates.py" \
  "input_file='/path/Cell1-2-Z.tif',output_dir='$RUN',preset_name='airyscan'"
"$F" $JVM --run "$S/SACHET_2_PreRun_SACHET.py" \
  "run_dir='$RUN',mode='unattended',only_ids='',overwrite=false"
"$F" $JVM --run "$S/SACHET_3_Review_Candidates.py" \
  "run_dir='$RUN',reviewer='',render_only=true,include_decided=true,max_cols=16"
#   (review itself needs a display; headless = render cards only)
"$F" $JVM --run "$S/SACHET_4_Export_Events.py" "run_dir='$RUN'"
"$F" $JVM --run "$S/SACHET_5_Detailed_SACHET.py" \
  "run_dir='$RUN',mode='unattended',only_ids='',overwrite=false,seeds_table=''"
```

Parameters you leave out take their defaults. In a headless session, script 5 falls back from `interactive` to
`unattended` and logs it. Script 3 without `render_only=true` logs "headless session – use render_only=true". Each
call costs about 5–6 s of Fiji start-up. The whole chain for 7 Airyscan cells took about 5 min wall time, most of it
JVM starts. The launcher name and options differ on Linux and Windows; this has not been tested.

---

## 8. Coordinates (read this before editing any CSV by hand)

- **Pixel-index convention everywhere**: the centre of pixel column i is at x = i. This matches TrackMate's positions
  and SACHET's own output (measured on the synthetic benchmark: −0.004 / +0.016 px mean error).
- `seeds.csv` seeds are in **crop** coordinates: seed(crop) = seed(analysis) − crop_x0/y0, and frame(crop) =
  frame(analysis) − crop_f0. They are passed to SACHET unchanged.
- Raw grid: raw_index = (analysis_index + 0.5) × bin_factor − 0.5. For example, with 3 × 3 binning the analysis seed
  (21.15, 22.75) maps to raw (64.45, 69.25).
- Do **not** add 0.5 (the ImageJ ROI corner convention) to seeds. On small objects a 0.5 px offset changes SACHET's
  result (section 9).

---

## 9. Troubleshooting

| Symptom | Cause / what to do |
|---|---|
| `ClassNotFound com.mycompany…` / `PolarLines` unknown | Contour jar missing: put `Demo_Plugins-0.1.0-SNAPSHOT.jar` in `Fiji.app/plugins/` (or give `--class-path`) and restart |
| `sachet_run_lib.py not found` / SACHET `.js` not found | All scripts must be in the same folder (`Fiji.app/scripts/Plugins/SACHET/`), or start Fiji with `-Dsachet.dir=<folder>` |
| `presets.json not found` | Copy it to `Fiji.app/scripts/Plugins/SACHET/presets.json` or pick the file in the dialog |
| **Pre-run tracks 0–1 frames on most candidates** | The candidates are puncta (flag PUNCTUM); SACHET needs a ring with a lumen. On the DeltaVision cell no candidate was ring-resolvable (median radius 2.3 px). This is expected; see known limitations |
| **Result flips when the seed moves slightly** | **Seed sensitivity** on small objects: moving the seed by ±0.5 px changed the number of tracked frames for 12 of 30 test candidates (e.g. DV C016 29 → 0 frames, C018 1 → 27) and for 1 of 7 Airyscan events (6 ↔ 13 frames). Place the seed on the lumen centre; use interactive stage 5 and re-seed; do not trust a single unattended outcome |
| Seed appears half a pixel off / SACHET starts off-centre | A seed was written in the +0.5 (ROI-corner) convention. Use pixel indices (section 8) |
| **Large rings lost after a few frames** (Airyscan, R ≈ 7 px) | LINE_LENGTH is too short for the ring. The airyscan preset uses LINE_LENGTH ≥ 16 and PSF_SIGMA 2.0; for larger rings raise LINE_LENGTH in `events/seeds.csv` (the SACHET search line must reach well beyond the membrane, ~1.4 R + 4) and re-run stage 5 |
| SACHET "tracks" every frame but the card says `SACHET DRIFT` | The contour moved to a neighbour. Reject, or move the seed and accept, then re-seed in interactive stage 5 |
| **Headless Fiji does not exit** after script 1 or 4 (Airyscan preset) | ImageJ's shared Gaussian-filter thread pool (`ThreadUtil.threadPoolExecutor`) keeps non-daemon threads alive. Fixed: scripts 1 and 4 shut the pool down at the end of headless runs. If you write your own headless macros that call GaussianBlur, do the same, or kill the process after the outputs are written |
| `VerifyError … NonBlockingGenericDialog` | Only with the PUBLIC SACHET script in a headless JVM; the pipeline script loads the dialog lazily |
| Script 1 aborted with a Java NullPointerException in CurveFitter ("this.pgm is null") | A race in ImageJ's macro interpreter under parallel fitting. Script 1 v1.2.0 retries each fit start up to 3 times. If it still happens, set Threads = 1 |
| `Detector 'Cellpose' selected but TrackMate-Cellpose is not installed` | Install the update site and a cellpose environment, or use LoG. **The Cellpose path is untested** |
| Frame interval or pixel size wrong | Check `run_log.json`. Set them in script 1 (e.g. metadata said 9.9944 s where 10 s was nominal) |
| Card τ/lag differ from `prerun_summary.csv` | Only when R² ≈ 0 (flat fit, parameters undetermined); ignore them (section 5.2) |
| Candidate count 0 on Airyscan data | Try ring mode (preset `airyscan`). If still 0, add events by hand at review (*Add missed event…*); the rules are strict |

---

## 10. Known limitations

1. **The interactive parts have not been run on a display yet.** This covers the review window of script 3 (card,
   adjust window, toggle box/seed, Back, Stop & save, Add missed event, resume) and the interactive re-seeding and
   correction of script 5. They were only checked for compilation, API signatures and headless fall-back. The
   first-session checklist below is meant to close this gap.
2. **Small puncta below the ring limit are not SACHET-suitable.** SACHET fits a contour to a membrane around a lumen,
   and on puncta it fails at the seed or depends on the seed position. The DeltaVision test cell had 0/19
   ring-resolvable candidates.
3. **The candidate rules and the airyscan preset were tuned on 2 Airyscan files** (Cell1-3-Z, Cell2-2-Z; one
   prototype candidate each) and checked on 5 held-out files. Recovery of the Python prototype's events was partial:
   2/4 candidates, and 0/20 near-misses became candidates, although 20/20 were tracked. All such numbers are
   provisional.
4. Long TrackMate tracks can merge two objects (identity switch). The rules on whole-track, max-normalised traces then
   reject the track or produce STEP-LIKE candidates. The review card is designed to expose this.
5. The ring-radius estimator returns ≈ 1 px for filled objects. This is correct as a hollowness measure, but it makes
   PUNCTUM the most common flag on Airyscan.
6. `otsu_log` is a weak spot filter (it keeps 60–82 % of spots). The review workload stays small only because the rules
   are strict.
7. The Cellpose detector is implemented but untested.
8. Unattended SACHET numbers (stages 2 and 5 in unattended mode) test the plumbing; they are not kinetic measurements.
   The intended measurement is interactive stage 5 with operator re-seeding.
9. The contour plugin jar is binary-only until its source is located.
10. Tested only on macOS arm64 with the Fiji build listed in section 1.
11. **Fixed in v1.0.1: export seed now uses the same SACHET contour as the review card.** v1.0 took the seed from `contours.csv` rows with `roi_index 0`, while the card draws `roi_index 1` (the contour polygon), so the two centres differed by 0.45–1.58 px on the Airyscan test pre-runs. Script 4 now uses `roi_index 1` (falling back to 0 only where 1 is absent); on the four Airyscan test runs the exported seeds coincide with the card contour centre (0 px). Candidates whose pre-run produced no contour keep the detector seed.

## 11. What the test runs found (for orientation)

| Data | Mode | Tracks (≥ 8 frames) | Candidates | Pre-run ≥ 80 % tracked | Looked like a clean conversion |
|---|---|---|---|---|---|
| DeltaVision Cell2 (1 cell) | spot | 1 284 (414) | 19 (5 partial, 19 PUNCTUM) | 2/19 | 0 SACHET-measurable (all 19 PUNCTUM) |
| Airyscan, 7 cells | ring | 1 031 (630) | 7 (0–2 per cell; 5 PUNCTUM) | 2/7 (both with SACHET DRIFT) | 0 of 7 by the card criteria |

Review decisions in the tests were **scripted** (every candidate accepted so the chain could run), not human.
Unattended stage 5 gave no event with R² ≥ 0.5 in both channels (2/7 in Rab5 only). Details are in
`test/TEST_REPORT_stage1_track.md`, `test/review_track/TEST_REPORT_review_track.md` and
`test/TEST_REPORT_integration.md`.

---

## 12. FIRST-SESSION CHECKLIST (lead author, Airyscan Cell1-2-Z, on a workstation with a display)

Goal: run the interactive steps for the first time and report what fails. Use a **new** run folder so the headless
test outputs stay untouched, e.g. `~/Documents/SACHET_first_session/run_Cell1-2-Z/`.
Raw file: `…/2026_EndosomeMaturationPaper/SACHET_TestCrowededRealData/Cell1-2-Z.tif` (2 c, 10 z, 60 t, 342 × 375 px,
42.6 nm, 38.93 s/frame).
Expected values from the headless test are given in brackets.

**A. Installation**
- [ ] Jar in `Fiji.app/plugins/`; scripts + `presets.json` in `Fiji.app/scripts/Plugins/SACHET/`; Fiji restarted.
- [ ] *Plugins ▸ SACHET* lists SACHET 1–5 and the tracking script.

**B. Script 1 (menu, not headless)**
- [ ] Input = Cell1-2-Z.tif, preset `airyscan`, everything else default. Does the dialog lay out correctly?
- [ ] Runs without error [script ≈ 24 s; 389 tracks, 238 ≥ 8 frames, **1 candidate C001**, ring-resolvable, flag STEP-LIKE].
- [ ] The candidates map is shown at the end and matches `docs/images/candidates_map_Cell1-2-Z_airyscan.png`.

**C. Script 2**
- [ ] Mode `unattended` [C001 tracked 23/23 frames, never lost; ≈ 1.5 s].

**D. Script 3 — the part that has never been run**
- [ ] Reviewer = your initials, *Render cards only* OFF.
- [ ] Three windows open: the card, *SACHET adjust*, and the dialog. Is the card readable at your screen size? Does it
      look like `docs/images/example_accept_looking_Cell1-2-Z_C001.png` (flags STEP-LIKE, SACHET DRIFT 9/21, Rab7 no
      clean transition)?
- [ ] Move the crop rectangle in *SACHET adjust*; press **Toggle box / seed ROI**; move the seed point; change the
      first frame; tick *Use the adjusted box / seed / frames*.
- [ ] Choose a decision (for the test: `unsure`), type a comment, press **Save & next**. Check that
      `review/review_decisions.csv` has the row with your edited box/seed and a plausible `review_seconds`.
- [ ] **Add missed event…**: for example the prototype candidate A004, which script 1 did not propose (Fiji track 35,
      near analysis pixel x ≈ 49, y ≈ 42 at slider frame 3, i.e. 0-based frame 2). Click its lumen, give a last frame,
      confirm → row `M001`, decision `added`.
- [ ] Test **Back** (returns to C001 with the saved values?) and **Stop & save**.
- [ ] Run script 3 again: does it **resume** (skip the decided candidate) and say so?
- [ ] Note anything confusing: button labels, 1-based vs 0-based frames, window placement, focus problems, whether the
      non-blocking dialog lets you use the point tool.

**E. Script 4**
- [ ] Tick *Also export 'unsure'* (C001 was marked unsure above). Check `events/export_log.csv`: C001 seed_source
      `user` if you moved the seed, else `sachet_prerun` [(25.23, 33.43), frame 5, LINE_LENGTH 16]; M001 seed_source
      `user`.
- [ ] Open `events/C001.tif` and `events_raw/C001.tif` [141 × 141 px, 42.6 nm]; same region?

**F. Script 5 — interactive**
- [ ] Mode `interactive`. For each event SACHET should open the crop, track, and prompt *"Pick a point to continue"*
      when lost. Re-seed at least once and cancel once.
- [ ] In the correction loop, correct one frame, then Cancel.
- [ ] Check `sachet/C001/reseeds.csv` (kinds `manual_reseed`, `correction`), `sachet/sachet_summary.csv` and
      `sachet/results_combined.csv` (decision, `s1_*`, `prerun_*` columns).
      [Unattended reference: 23 frames, τ Rab5 133 s, R² 0.95; Rab7 flat, R² 0.00.]
- [ ] Load `sachet/C001/RoiSet.zip` in the ROI Manager over `events/C001.tif`: are the contours on the membrane?

**G. Report back**
- [ ] Fiji version (*Help ▸ About*), OS, screen size.
- [ ] For every failed box: the step, what you clicked, the error text (*Window ▸ Console*, and the Log window) and a
      screenshot.
- [ ] The run folder's `review/review_decisions.csv`, `events/export_log.csv`, `sachet/results_combined.csv` and
      `run_log.json`.
- [ ] Your judgement: is the card enough to decide? What is missing? How long did one card take?
