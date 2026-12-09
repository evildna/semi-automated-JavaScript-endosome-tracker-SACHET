# SACHET pipeline — stages 2, 3 and 5 (pre-run, review, detailed SACHET) — user guide

Written by the "Review and SACHET" build track, 27 Sep 2026. File formats: `docs/FORMATS.md` (binding). This guide
covers the files below; stage 1 (`SACHET_1_Find_Candidates.py`) and stage 4 (`SACHET_4_Export_Events.py`) are documented
by the Stage-1 track.

| File (scripts/) | Role |
|---|---|
| `SACHET_Endosome_Tracking_pipeline.js` | corrected, parameterised SACHET (JavaScript). Menu command on its own (behaves like the public script on the front image) and the engine called by stages 2 and 5 |
| `sachet_run_lib.py` | shared Jython library (run SACHET through the ScriptService, parse its output, arctan fits with CurveFitter, trace plots, event loop). Not a command |
| `SACHET_2_PreRun_SACHET.py` | stage 2: SACHET unattended on every provisional crop → `sachet_prerun/` |
| `SACHET_3_Review_Candidates.py` | stage 3: one-by-one decision cards, Accept / Reject / Unsure, adjust box/seed, add missed events, resume |
| `SACHET_5_Detailed_SACHET.py` | stage 5: SACHET interactively (default) on the exported events → `sachet/`, summary and combined table |

## 1. Installation

1. Fiji with TrackMate (stock Fiji ≥ 2.14; tested with ImageJ 1.54p, TrackMate 7.14, Jython 2.7.4, Nashorn 15.6).
2. The SACHET contour plugin `Demo_Plugins-0.1.0-SNAPSHOT.jar` (classes `com.mycompany.lineinterpolate.PolarLines`,
   `com.mycompany.bayesian.MinimumErrorSolver`) → copy into `Fiji.app/plugins/`, restart Fiji.
3. Copy the whole `scripts/` folder content to `Fiji.app/scripts/Plugins/SACHET/` (all `SACHET_*.py`, the `.js` and
   `sachet_run_lib.py` must sit in the SAME folder). Restart Fiji → menu *Plugins › SACHET*.
   The scripts find the library and the `.js` in that folder; alternatively start Fiji with `-Dsachet.dir=<folder>`.
4. Nothing else is needed (no external Python). The optional Cellpose detector of stage 1 is the only external dependency.

## 2. Stage 2 — SACHET pre-run (`SACHET_2_PreRun_SACHET`)

Dialog: run folder; mode `unattended` (default: no re-seeding, the track ends at the first lost frame) or
`unattended_auto_reseed` (lost frame skipped, next frame re-seeded at the last good centroid, ends after 10 consecutive
losses); optional list of candidate ids; re-run. Typical runtime 0.05–0.6 s per candidate (19 candidates in 4 s).
Output per candidate `sachet_prerun/<candidate_id>/`: `Polygon Metric.csv`, `Values.csv`, `contours.csv`, `RoiSet.zip`,
`params.txt`, `reseeds.csv`, `trace.png`; and `sachet_prerun/prerun_summary.csv`, `prerun_log.json`, key `stage2_prerun`
in `run_log.json`. Candidates already pre-run are only re-summarised (resume).

`prerun_summary.csv` columns: the `sachet_summary.csv` columns (below) + `tracked_frames` (= frames_tracked),
`crop_frames` (frames in the crop), `tracked_fraction` = tracked / (crop_frames − seed_frame), `lost_at_frame`
(first failed frame in ANALYSIS-image frames, 0-based; −1 = never lost), `median_step_um`, `max_step_um` (SACHET hull
centroid displacement between consecutive tracked frames).

## 3. Stage 3 — review (`SACHET_3_Review_Candidates`)

Dialog: run folder, reviewer initials, *render cards only* (writes every card to `review/cards/` without windows —
works headless; used for testing and for figures), max frames per montage row (16).

**The card** (one image window per candidate, sorted by score):
- top-left: whole field at the middle frame (Rab5 magenta, Rab7 green), crop box (yellow), detector track (yellow line),
  SACHET centroid path (cyan), scale bar;
- top-right: identity, stage-1 rule results, **SACHET pre-run** (tracked X/Y frames, lost at frame Z, τRab5, τRab7, lag,
  R²), flags, and the three questions;
- montage: Rab5 row, Rab7 row, merge row; fixed contrast per channel (1st–99.7th percentile of the shown window);
  **solid cyan = SACHET contour**, dashed yellow = detector radius (+ = centre); `not detected` (detector) and
  `SACHET lost` / `SACHET skipped` labels; the frames at the fitted Rab5 / Rab7 midpoints are framed magenta / green
  (SACHET fits when available, otherwise detector fits; a midpoint outside the shown frames is not framed);
- (a) SACHET membrane traces (min–max normalised) with arctan fits (bold) and detector traces (faint);
- (b) SACHET centroid step per frame (red circle = step > half the median SACHET radius) and (c) SACHET contour radius
  over time (faint = detector radius).
Flags added by the card: `SACHET pre-run failed` (tracked_fraction < 0.8), `NO SACHET PRE-RUN` (detector-only card),
`SACHET DRIFT` (SACHET centre > 1 detector radius from the detector position in > 20 % of the shared frames — SACHET
may have jumped to a neighbour even if it "tracked" every frame), `no clean transition` (SACHET fit R² < 0.5) and
midpoint outside the shown frames.

**Decisions.** A second window, *SACHET adjust*, shows the analysis image (composite) at the seed frame with the crop box
as a Rectangle ROI. The non-blocking dialog offers:
- `accept / reject / unsure` and a comment (write `punctum` when question 3 is "no");
- *Use the adjusted box / seed / frames*: move the rectangle; press **Toggle box / seed ROI** to get the seed point,
  go to the seed frame (the first frame SACHET should track) and drag the point onto the lumen; edit first/last frame;
- **Save & next**, **Back**, **Stop & save**;
- **Add missed event…**: go to the first frame of an endosome that stage 1 missed, click its lumen with the point tool,
  give the last frame (and optional padding frames/box size) → a row `M001…` with decision `added`.
Frames are shown 1-based (as on the ImageJ slider); all CSV files store 0-based frames.
`review/review_decisions.csv` is rewritten after every decision (columns in FORMATS.md) and the script resumes at the
first undecided candidate; `review_seconds` is the time the card was open (summed over revisits). Cards are saved to
`review/cards/<candidate_id>.png` (re-rendered with the edited box if the user changed it). Key `stage3_review` in
`run_log.json`.

## 4. Stage 5 — detailed SACHET (`SACHET_5_Detailed_SACHET`)

Dialog: run folder; mode `interactive` (default) / `unattended` / `unattended_auto_reseed`; ids; re-run; optional seeds
table (default `events/seeds.csv` from stage 4). In interactive mode each event opens in turn and SACHET behaves exactly
like the public script: when the contour is lost it asks *"Pick a point to continue"* (click the lumen, OK; Cancel ends
the track), and after tracking it offers frame-by-frame correction (go to a frame, place a point, OK; Cancel = done).
Output: `sachet/<event_id>/` (as in stage 2, plus re-seeds/corrections in `reseeds.csv`), `sachet/sachet_summary.csv`,
`sachet/results_combined.csv` (summary + review decision + stage-1 values `s1_*` + pre-run values `prerun_*`),
`sachet/sachet_log.json`, key `stage5_detailed_sachet` in `run_log.json`.

`sachet_summary.csv`: `event_id, frames_tracked, reseeds, tau_rab5_s, t0_rab5_s, r2_rab5, tau_rab7_s, t0_rab7_s, r2_rab7,
lag_s, median_radius_um, notes` + (additions) `A_rab5, A_rab7, mode, runtime_s, pixel_um, frame_interval_s, crop_f0,
seed_frame`. t0 = RECORDING time of the analysis image (crop_f0 added) so it is comparable with candidates.csv;
lag = t0_rab7 − t0_rab5; median_radius_um = median of the plugin's `Median Radius` column; A = amplitude on the min–max
normalised trace.

**Arctan fits** (all stages): ImageJ CurveFitter custom formula `y = a + b*(0.5 ∓ atan((x-c)/d)/PI)` (− Rab5, + Rab7),
a = offset, b = A, c = t0, d = τ, bounds as candidate_rules.py (b ∈ [0,5], a ∈ [−2,2], τ ∈ [0.3 Δt, 2W],
t0 ∈ [t1 − W/2, t2 + W/2]) implemented as NaN outside the bounds, 15 starts (5 t0 × 3 τ), lowest SSE kept; fitted to
the min–max normalised SACHET ring means (τ, t0 and R² are invariant to that affine normalisation).

## 5. The corrected SACHET script

`SACHET_Endosome_Tracking_pipeline.js` = the public `SACHET_Endosome_Tracking.js` with the changes listed in its header:
(1) normalisation-order bug fix (sum before `getAreaGrowShrink()`, per channel), (2) `#@` parameters, (3) CSV/ROI output,
(4) interactive vs unattended (+ auto re-seed) modes, (5) failed-fit rows removed, rows keyed by frame, re-seed log,
(6) lazy loading of `NonBlockingGenericDialog` (its class does not verify in a headless JVM), (7) start at any frame.
Headless reproduction (see `test/review_track/TEST_REPORT_review_track.md`): identical to `SACHET_batch.js` /
`SACHET_batch_reseed.js` to the last digit (A_snr08 and B_radius08px).

Headless command (macOS; `--headless` must NOT be passed to the jaunch launcher; give an explicit heap):
```
F="/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64"
"$F" --heap 6g -Djava.awt.headless=true --class-path <lib>/Demo_Plugins-0.1.0-SNAPSHOT.jar -Dsachet.dir=<scripts> \
     --run <scripts>/SACHET_2_PreRun_SACHET.py "run_dir='<run>',mode='unattended',only_ids='',overwrite=false"
"$F" --heap 6g -Djava.awt.headless=true -Dsachet.dir=<scripts> \
     --run <scripts>/SACHET_3_Review_Candidates.py "run_dir='<run>',reviewer='',render_only=true,include_decided=true,max_cols=16"
"$F" --heap 6g -Djava.awt.headless=true --class-path <lib>/Demo_Plugins-0.1.0-SNAPSHOT.jar -Dsachet.dir=<scripts> \
     --run <scripts>/SACHET_5_Detailed_SACHET.py "run_dir='<run>',mode='unattended',only_ids='',overwrite=false,seeds_table=''"
```

## 6. Coordinates (read with FORMATS.md 3.2)

- seeds.csv seeds are passed to SACHET unchanged (`new PointRoi(seed_x, seed_y)`).
- Measured on the synthetic benchmark (A_snr08; truth rendered with pixel i centred at i) SACHET's output centroids and
  contour vertices agree with the truth centre to −0.004 / +0.016 px (mean signed error x / y), i.e. **SACHET output
  coordinates behave as pixel-index coordinates of the crop** (the plugin samples with `getInterpolatedValue`, which
  puts pixel centres at integers). The cards therefore map SACHET output to the analysis image as
  `x_analysis = x_crop + crop_x0` (no 0.5 shift). FORMATS 3.2 currently states that contours.csv uses the ImageJ ROI
  (+0.5) convention; by this measurement it does not. A seed given in the +0.5 convention starts the search 0.5 px off
  centre. On the 30 substitute test candidates this 0.5 px shift changed the number of pre-run frames of 12 candidates
  (`test/review_track/seed_convention_sensitivity.csv`; e.g. DV C016 29 → 0, C018 1 → 27, Airyscan C001 4 → 26):
  on these mostly punctum-sized objects SACHET's first contour is seed-sensitive, so a pre-run failure or success on a
  single seed is weak evidence — which is why the card shows the contour itself and the reviewer decides.

## 7. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `Unrecognized ... PolarLines` / `ClassNotFound com.mycompany...` | contour plugin jar not in `Fiji.app/plugins/` (or give `--class-path`) |
| `sachet_run_lib.py not found` | copy the library next to the SACHET scripts or start Fiji with `-Dsachet.dir=` |
| `VerifyError ... NonBlockingGenericDialog` | only in headless sessions with the PUBLIC script; the pipeline script loads it lazily |
| Pre-run tracks 0–1 frames on most candidates | the candidates are puncta (radius < 3 σ_PSF, flag PUNCTUM): SACHET needs a ring with a lumen. On the DeltaVision test cell 13/19 candidates were lost at the seed frame (0 ring-resolvable candidates) |
| SACHET "tracks" every frame but the card shows `SACHET DRIFT` | the contour moved to a neighbour; reject, or adjust the seed and accept, then use interactive stage 5 |
| Pre-run lost after a few frames on large rings (Airyscan, R ≈ 7 px) | LINE_LENGTH = ⌈1.4 R + 4⌉ (15) is short for this ring; on A002 LINE_LENGTH 20 or PSF_SIGMA 2.0 tracked all 26 frames (`test/review_track/probe_A002/probe_summary.csv`, one event — provisional). Use interactive stage 5 and re-seed, or edit LINE_LENGTH in events/seeds.csv |
| Headless run of stage 3 without render_only | logs "headless session - use render_only=true" (review needs a display) |
| `interactive` requested in a headless session | stage 5 falls back to unattended and logs it |

## 8. Methods text (stages 2, 3, 5; for the paper)

*SACHET pre-run, review and detailed analysis.* Every conversion candidate was first measured by SACHET without user
interaction: the corrected SACHET script (public script with the ring-mean normalisation evaluated after the intensity
sum; parameters NUM_ANGLES 20, LINE_LENGTH ⌈1.4 R + 4⌉ ≥ 13 px, PSF_SIGMA from the preset, INTERPOLATION_WIDE 20,
OVERSAMPLING 10) was run on the candidate crop from the seed (first detection) and the track ended at the first frame
whose contour failed. A decision card per candidate combined the whole-field position, Rab5, Rab7 and merged montages
with the SACHET contour and the detector outline, SACHET's membrane-restricted Rab5 and Rab7 traces with arctan fits
(y = a + A[0.5 ∓ arctan((t − t0)/τ)/π], ImageJ CurveFitter, bounds as in the candidate rules, 15 starts), and an identity
panel (centroid step per frame and contour radius over time). The reviewer answered three questions — same endosome
throughout, Rab5 falls while Rab7 rises, hollow ring rather than punctum — and accepted, rejected or marked the candidate
unsure, optionally correcting the crop box and seed or adding events the detector had missed; decisions and review
times were saved after every card. Accepted events were then re-analysed with SACHET in its original interactive mode
(manual re-seeding after a lost contour and frame-by-frame correction), and τ, t0, the Rab5→Rab7 lag (t0,Rab7 − t0,Rab5)
and R² were obtained from arctan fits to the SACHET traces.
