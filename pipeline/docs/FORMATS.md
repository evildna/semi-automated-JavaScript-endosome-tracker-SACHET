# SACHET pipeline — shared file formats (FORMATS.md)

Owner: Stage-1 track. Section 1 is the SHARED INTERFACE as agreed, reproduced verbatim. Section 2 records the design change
(pre-run of SACHET before review; renamed scripts, new folders). Section 3 adds clarifications. Revision 3 corrected the pixel
convention of seeds.csv / SACHET outputs (3.2: pixel index everywhere) and separated the SACHET PSF_SIGMA / LINE_LENGTH minimum
from the detection PSF (3.7, 3.10). Where section 3 refines a section-1 phrase (e.g. "PSF_SIGMA (preset psf_sigma_px)"), section 3 applies. Clarifications only ADD detail;
no field of section 1 is renamed, removed or re-ordered.
`<out>` = the run folder chosen in script 1; `<PL>` = the SACHET_Pipeline folder (or `Fiji.app/scripts/Plugins/SACHET/`
after installation).

---------------------------------------------------------------------------------------------------------------------------

## 1. Shared interface (verbatim)

- Coordinates: all x/y are in the ANALYSIS image grid (after projection, smoothing and binning), 0-based pixels; frames are 0-based; times t_s = frame × frame_interval_s. run_log.json records bin factor and raw pixel size so crops can be traced back to raw.
- <out>/run_log.json: script version, date, input path, preset name + every parameter, raw and analysis pixel size (µm), frame interval (s), channel indices, detector settings, counts, runtimes per stage.
- <out>/analysis_image.tif: the preprocessed 2-channel T×C×Y×X analysis image (calibrated) used by scripts 2–3 (so they never redo preprocessing).
- <out>/tracks.csv: track_id, frame, t_s, x, y, radius_px, quality, R_mean, G_mean, R_bg, G_bg, R_net, G_net   (bg = median of an annulus 0.3–0.8 µm outside the spot, excluding other spots; net = mean − bg).
- <out>/candidates.csv: candidate_id (C001…), track_id, frame_first, frame_last, n_detections, x_median, y_median, radius_px, ring_resolvable (radius_px ≥ 3·psf_sigma_px), partial, score, r2_rab5, r2_rab7, A_rab5, A_rab7, t0_rab5_s, t0_rab7_s, tau_rab5_s, tau_rab7_s, dt0_s, df_red_fraction, max_step_px, flags (semicolon-separated: STEP-LIKE, JUMP-AT-MIDPOINT, RAB7-BEFORE-RAB5, PARTIAL, PUNCTUM), crop_x0, crop_y0, crop_w, crop_h, crop_f0, crop_f1, seed_x, seed_y, seed_frame (seed in ANALYSIS-image coordinates at seed_frame = first detection frame).
- <out>/candidates_map.png (+ .tif with overlay): whole field, numbered crop boxes.
- <out>/review/review_decisions.csv: candidate_id, decision (accept|reject|unsure|added), comment, crop_x0, crop_y0, crop_w, crop_h, crop_f0, crop_f1, seed_x, seed_y, seed_frame (possibly edited by the user; 'added' rows are user-created events with ids M001…), reviewer, timestamp_iso, review_seconds. Written after EVERY decision; the script resumes from it.
- <out>/review/cards/<candidate_id>.png: the rendered card.
- <out>/crops/<event_id>.tif (T×C×Y×X crop of analysis_image over crop_f0..crop_f1, calibrated) and <out>/crops/seeds.csv: event_id, crop_file, pixel_um, frame_interval_s, seed_x, seed_y, seed_frame (all in CROP coordinates/frames), LINE_LENGTH (= ceil(1.4·radius_px + 4), minimum 13), PSF_SIGMA (preset psf_sigma_px), NUM_ANGLES (20), preset, source_image, crop_x0, crop_y0, crop_f0, crop_f1.
- <out>/sachet/<event_id>/ : Polygon Metric.csv, Values.csv, contours.csv, RoiSet.zip, params.txt, reseeds.csv; <out>/sachet/sachet_summary.csv: event_id, frames_tracked, reseeds, tau_rab5_s, t0_rab5_s, r2_rab5, tau_rab7_s, t0_rab7_s, r2_rab7, lag_s, median_radius_um, notes.
- Arctan model everywhere: y = off + A·(0.5 − atan((t − t0)/τ)/π) for Rab5 (falling) and y = off + A·(0.5 + atan((t − t0)/τ)/π) for Rab7 (rising); in ImageJ CurveFitter as a custom formula with parameters a,b,c,d.
- <PL>/presets/presets.json: { "camera": {...}, "deconvolved_widefield": {...}, "airyscan": {...} } each with: projection (mip|bestfocus3|none), gaussian_sigma_px (on raw grid), bin_factor (or 'auto': choose so the median object radius lands at 4–6 px), psf_sigma_px (on analysis grid), object_radius_um, trackmate (quality threshold rule, median filter, linking max distance as × radius, gap closing), min_track_frames (8), rule thresholds (amp ≥ 3 × residual SD, R² ≥ 0.5, df ≥ 0.3). Airyscan preset: Gaussian σ 1.5 px on the 42.6 nm grid, z-max, 3×3 binning; deconvolved widefield: bin to ≈129 nm, z-max; camera: none/bin auto.

---------------------------------------------------------------------------------------------------------------------------

## 2. Design change (revision 2): SACHET is pre-run on every candidate before review

Script order and names (all in `<PL>/scripts/`, installed to `Fiji.app/scripts/Plugins/SACHET/`, shown as
*Plugins › SACHET › …*):

| # | script | reads | writes |
|---|---|---|---|
| 1 | `SACHET_1_Find_Candidates.py` | raw image, presets.json | run_log.json, analysis_image.tif, detection_image.tif, tracks.csv, candidates.csv, candidates_map.png/.tif, **prerun_crops/<candidate_id>.tif + prerun_crops/seeds.csv** |
| 2 | `SACHET_2_PreRun_SACHET.py` | prerun_crops/ | **sachet_prerun/<candidate_id>/** (Polygon Metric.csv, Values.csv, contours.csv, RoiSet.zip, params.txt), **sachet_prerun/prerun_summary.csv** |
| 3 | `SACHET_3_Review_Candidates.py` | everything above | review/review_decisions.csv, review/cards/<candidate_id>.png |
| 4 | `SACHET_4_Export_Events.py` (was Export_Crops) | review_decisions.csv, analysis_image.tif, raw image, sachet_prerun/ | **events/<event_id>.tif, events/seeds.csv, events_raw/<event_id>.tif, events_raw/mapping.csv, events/export_log.csv** |
| 5 | `SACHET_5_Detailed_SACHET.py` (was Run_SACHET) | events/ | sachet/<event_id>/, sachet/sachet_summary.csv, per-event trace PNG, combined results table |

The former `<out>/crops/` folder is replaced by two folders with the SAME schema as section 1 `crops/`:

- `<out>/prerun_crops/<candidate_id>.tif` + `<out>/prerun_crops/seeds.csv` — written by script 1 for EVERY candidate, with the
  boxes/frames/seed of candidates.csv; `event_id` = `candidate_id`.
- `<out>/events/<event_id>.tif` + `<out>/events/seeds.csv` — written by script 4 for accepted (+ added, optionally unsure)
  events with the (possibly edited) boxes/frames of review_decisions.csv. `event_id` = the candidate_id (C###) or the
  user-created id (M###).

`<out>/sachet_prerun/prerun_summary.csv` = the sachet_summary.csv columns (section 1) followed by
`tracked_frames, crop_frames, tracked_fraction, lost_at_frame, median_step_um, max_step_um` (owned by the review track; the
pre-run does no re-seeding, so `reseeds` = 0 and there is no reseeds.csv).

New files of script 4 (Stage-1 track):

- `<out>/events_raw/<event_id>.tif` — the same box and frames mapped back to the ORIGINAL raw pixel grid (native pixel size,
  no binning, no Gaussian smoothing unless the option `raw_apply_gaussian` is set), channels Rab5, Rab7 in that order,
  projected with the preset projection (mip / bestfocus3 / none), T×C×Y×X float32, calibrated with the raw pixel size.
- `<out>/events_raw/mapping.csv` — one row per event:
  `event_id, raw_file, raw_image, bin_factor, raw_pixel_um, analysis_pixel_um, analysis_x0, analysis_y0, analysis_w, analysis_h,
  raw_x0, raw_y0, raw_w, raw_h, f0, f1, projection, gaussian_sigma_px_applied, raw_seed_x, raw_seed_y, seed_frame`
  with `raw_x0 = analysis_x0 × bin_factor`, `raw_w = analysis_w × bin_factor` (same for y), frames unchanged
  (no temporal binning); `raw_seed_x/y` = the events/seeds.csv seed converted to the raw crop (pixel-index convention, see 3.2):
  **`raw_index = (analysis_index + 0.5) × bin_factor − 0.5`** (inverse: `analysis_index = (raw_index + 0.5)/bin_factor − 0.5`).
  The analysis pixel `j` covers raw pixels `j·b … j·b + b − 1` (a raw pixel `i_raw` lies in analysis pixel `floor(i_raw / b)`),
  and its centre `j` corresponds to the raw position `(j + 0.5)·b − 0.5`. The formula is also written to run_log.json
  (`raw_mapping`, and in `stage4_export_events`).
- `<out>/events/export_log.csv` — `event_id, decision, seed_source (user|sachet_prerun|detector), seed_x, seed_y, seed_frame,
  prerun_frame_used, radius_px, LINE_LENGTH, crop_file, raw_file, n_frames, notes` (seeds in CROP coordinates as in seeds.csv).

---------------------------------------------------------------------------------------------------------------------------

## 3. Clarifications (added by the Stage-1 track; binding for all scripts)

### 3.1 General
- CSV: comma-separated, UTF-8, one header row, `.` as decimal separator, no index column. Booleans are written `True`/`False`
  (readers must also accept `true/false/1/0`). Missing numbers are empty fields (readers must also accept `nan`/`NaN`).
- Floats are written with up to 4 decimals (positions, radii), 6 significant digits otherwise.
- Channel order in every image written by the pipeline (analysis_image.tif, prerun_crops/, events/, events_raw/) is
  **C0 = Rab5, C1 = Rab7**, whatever the channel indices of the raw file (`rab5_channel`, `rab7_channel`, 0-based, are recorded
  in run_log.json). In tracks.csv, `R_*` = Rab5 and `G_*` = Rab7.
- All images are float32 ImageJ hyperstacks (TIFF), `unit = micron`, `pixelWidth = pixelHeight` = pixel size (µm),
  `frameInterval` = frame interval (s), dimensions C = 2, Z = 1, T = n frames, composite mode (Rab5 magenta, Rab7 green).
- Frames: 0-based in every CSV. ImageJ positions (`imp.setT()`) are 1-based: ImageJ T = frame + 1.
- `candidate_id` = `C` + 3-digit rank by score (C001 = highest score), unique within a run; user-added events use `M001…`.
- Times: `t0_*_s` are measured from frame 0 of the ANALYSIS image (t = frame × frame_interval_s); `tau_*_s` and `dt0_s`/`lag_s`
  are durations in seconds.

### 3.2 Pixel-coordinate conventions (important; corrected in revision 3)
ONE convention everywhere: the *pixel-index* convention, the centre of pixel column i is at x = i (row j at y = j).
- **tracks.csv, candidates.csv, review_decisions.csv**: x/y and seed_x/seed_y in analysis-image pixel indices (TrackMate's
  convention: POSITION_X / pixel_um). crop_x0/crop_y0 are integer pixel indices of the top-left pixel of the box;
  crop_w/crop_h are sizes in pixels; the box covers columns crop_x0 … crop_x0 + crop_w − 1. crop_f0/crop_f1 are inclusive.
- **seeds.csv (prerun_crops/, events/, and legacy crops/)**: seed_x/seed_y in pixel indices of the CROP:
  `seed_x(crop) = seed_x(analysis) − crop_x0`, `seed_y(crop) = seed_y(analysis) − crop_y0`,
  `seed_frame(crop) = seed_frame(analysis) − crop_f0`. They are passed unchanged to SACHET (`new PointRoi(seed_x, seed_y)`).
  SACHET starts tracking at ImageJ T = seed_frame + 1 (frames before the seed frame are padding and are not tracked).
- **SACHET outputs** (contours.csv `frame, roi_index, vertex, x, y`; Polygon Metric centroids) are pixel-index coordinates of the
  crop SACHET ran on (measured on the synthetic benchmark: SACHET centroids agree with the true centre to −0.004 / +0.016 px;
  the plugin samples with getInterpolatedValue, pixel centre at integer i). Frames in SACHET-native files are 1-based ImageJ T.
  Analysis coordinates: `x_analysis = x_crop + crop_x0` (no 0.5 shift).
- Revision note: revisions 1–2 of this file specified the ImageJ ROI (+0.5) convention for seeds.csv and contours.csv. That was
  wrong for SACHET (a +0.5 seed starts the search 0.5 px off centre); scripts 1 and 4 from version 1.1.0 on write pixel-index seeds.
- Raw grid (events_raw/): `raw_index = (analysis_index + 0.5) × bin_factor − 0.5` (section 2).

### 3.3 run_log.json
Top-level keys written by script 1: `script, script_version, date_iso, input_path, input_title, used_open_image, output_dir,
preset_name, preset_file, preset (the fully resolved preset dict actually used, after dialog overrides), overrides (dialog values
that replaced preset values), raw_pixel_um, analysis_pixel_um, bin_factor, gaussian_sigma_px, projection, psf_sigma_px,
sachet_psf_sigma_px, sachet_line_length_min, coordinate_convention, raw_mapping,
object_radius_um, object_radius_px, frame_interval_s, raw_dims {width,height,channels,slices,frames}, analysis_dims
{width,height,channels,frames}, rab5_channel, rab7_channel, detection_image {method, lo, hi}, detector {name, settings},
tracker {settings}, counts {...}, runtimes_s {...}, warnings [...]`.
Later scripts ADD a top-level key named after themselves (`stage2_prerun`, `stage3_review`, `stage4_export_events`,
`stage5_detailed_sachet`) with their own parameters, counts and runtimes, and never modify the stage-1 keys.

### 3.4 analysis_image.tif and detection_image.tif
- analysis_image.tif: order of operations = (1) channel selection (Rab5, Rab7), (2) Gaussian σ = gaussian_sigma_px on every raw
  2D plane (skipped if 0), (3) z projection (`mip` = maximum over all slices; `bestfocus3` = per-pixel local best focus:
  argmax over z of the Gaussian(σ 16 px)-smoothed squared Laplacian of the channel sum (each channel scaled by its 99.5th
  percentile in that frame), z-map median-filtered (radius 15 px), then the maximum of slices z_best − 1 … z_best + 1;
  `none` = single plane / already projected), (4) sum binning b × b (photon conserving; the right/bottom edge is cropped to a
  multiple of b). `bin_factor`: integer, `"auto"` (b = max(1, round(object_radius_um / (raw_pixel_um × 5))) so the object radius
  lands at ≈5 px, i.e. within 4–6 px), or `"target"` (b = max(1, round(target_pixel_um / raw_pixel_um))).
- detection_image.tif (additional file, T×Y×X float32): Σ_c clip((I_c − p1_c)/(p99.8_c − p1_c), 0, ∞) over the two channels
  of the analysis image (p = percentiles of the whole channel stack). TrackMate runs on this image.
  In ring mode (3.11) detection_image.tif is the RING-FILLED image computed from this sum (the image TrackMate actually saw);
  the unfilled sum is only used internally for the ring-radius profiles.

### 3.5 tracks.csv
- One row per detection that belongs to a TrackMate track (untracked spots are not written), sorted by track_id, frame.
- `x, y`: sub-pixel spot position (pixel-index convention). `quality`: TrackMate spot quality.
- `R_mean, G_mean`: mean of the analysis image inside the measurement disc (radius = detector radius, i.e. object_radius_um for
  LoG, the spot radius for Cellpose; pixels with centre distance ≤ r).
- `R_bg, G_bg`: median over the annulus a_in < d ≤ a_out, d = Euclidean distance (between pixel centres) to the nearest
  pixel of the measurement disc, i.e. the distance transform used by the prototype (a_in = 0.3 µm, a_out = 0.8 µm, in
  analysis pixels), excluding pixels inside the measurement discs of all other tracked spots of that frame; empty if < 5
  annulus pixels remain. `R_net = R_mean − R_bg`, `G_net = G_mean − G_bg` (these are the traces R, G of candidate_rules.py).
- `radius_px`: equivalent radius sqrt(area/π) of the object used for `ring_resolvable` and `LINE_LENGTH`.
  LoG detector: half-maximum radius on the detection image (connected region ≥ (peak + annulus median)/2 around the peak,
  within `halfmax_window_px` of the spot and within its Voronoi cell, holes filled) — the LoG radius itself is a fixed input
  and carries no size information. Cellpose detector: equivalent radius of the Cellpose ROI (TrackMate spot RADIUS).
- Ring mode (3.11) replaces the disc read-out: `x, y` = refined ring centre, `radius_px` = track-smoothed ring (ridge) radius,
  `R_mean, G_mean` = band mean, `R_bg, G_bg` = annulus median outside the band; five columns are appended:
  `x_det, y_det` (TrackMate position), `radius_raw_px` (per-detection ring radius before smoothing), `n_band`, `n_annulus`.

### 3.6 candidates.csv
- Only tracks with `is_candidate` = True under the rules of `candidate_rules.py` (ported unchanged; see the RULES block of
  SACHET_1_Find_Candidates.py) are written, sorted by score (descending). If `require_ring_resolvable` is true in the preset,
  non-resolvable tracks are dropped; otherwise they are kept with the flag PUNCTUM.
- `n_detections` = number of detections with finite R_net and G_net (= n_valid of the rules). `radius_px` = median of the
  track's radius_px. `x_median, y_median` = median position.
- Fit parameters: `A_*` = fitted amplitude A on the max-normalised trace (raw model amplitude, may extrapolate beyond the
  window); `r2_*` = R²; `t0_*_s` = t0 (frames) × frame_interval_s; `tau_*_s` = τ (frames) × frame_interval_s;
  `dt0_s` = t0_rab7_s − t0_rab5_s; `df_red_fraction` = mean f(last 3) − mean f(first 3) with f = Rn/(Rn + Gn).
- `max_step_px` = largest displacement between consecutive detections of the track.
- flags: `STEP-LIKE` = min(τ_Rab5, τ_Rab7) ≤ 0.31 frames (τ at its lower bound); `JUMP-AT-MIDPOINT` = displacement between the
  two detections bracketing t0_Rab5 or t0_Rab7 > `jump_at_midpoint_px` (3 px); `RAB7-BEFORE-RAB5` = dt0_s < 0; `PARTIAL` =
  partial; `PUNCTUM` = not ring_resolvable.
- Crop box: square of n = round(crop_um / pixel_um) px (forced odd), centred on (x_median, y_median), enlarged if the track
  extent + 2·(radius_px + 3) needs it (cap crop_max_um), clipped/shifted to lie inside the image (smaller only if the image is
  smaller). Frames: crop_f0 = max(0, frame_first − pad_frames), crop_f1 = min(T − 1, frame_last + pad_frames).
- Seed: detection position at seed_frame = frame_first (pixel-index convention).

### 3.7 seeds.csv
- `crop_file`: file name relative to the folder holding seeds.csv. `pixel_um`, `frame_interval_s` of the crop.
- `LINE_LENGTH = max(line_length_min, ceil(1.4 · radius_px + 4))` with `line_length_min` = preset `sachet.line_length_min`
  (13 for camera / deconvolved_widefield, 16 for airyscan; fallback `crop.line_length_min` = 13).
- `PSF_SIGMA` = the SACHET setting preset `sachet.psf_sigma_px` (deconvolved_widefield 1.25, airyscan 2.0; "auto" = the detection
  psf_sigma_px). This is kept SEPARATE from the detection/ring-resolvability `psf_sigma_px` (1.25 / 1.49): on the Airyscan
  candidate A002 (R ≈ 7 px) the rule values (LINE_LENGTH 14, PSF 1.49) lost the track after 4 frames, whereas LINE_LENGTH 15–20
  with PSF_SIGMA 2.0 tracked all 26 frames (review-track test). `NUM_ANGLES` = 20.
- `source_image`: absolute path of the RAW input image of the run; the crop pixels come from `<out>/analysis_image.tif`.
- `crop_x0, crop_y0, crop_f0, crop_f1`: position of the crop in the analysis image (pixel index / frame index).
- events/seeds.csv seed: (1) the user's seed from review_decisions.csv if it was edited (differs from candidates.csv by more
  than 0.5 px or in frame) or the event was added (M###); otherwise (2) the centre (vertex mean, pixel-index coordinates) of the
  SACHET pre-run contour (roi_index 0) on the first pre-run frame ≥ the event's seed frame and inside the event's frames, if
  the pre-run tracked that event; otherwise (3) the detector seed.

### 3.8 review_decisions.csv (reader rules used by script 4)
- If a candidate_id occurs more than once, the LAST row wins. Empty crop/seed fields are filled from candidates.csv.
- Exported: `accept` and `added`; `unsure` only when the option `include_unsure` is set.

### 3.9 Arctan fit (CurveFitter)
- Custom formula with a = off, b = A, c = t0, d = τ (t in frames):
  Rab5 `y = a + b*(0.5 - atan((x-c)/d)/PI)`, Rab7 `y = a + b*(0.5 + atan((x-c)/d)/PI)`, fitted to the max-normalised traces.
- Bounds as in candidate_rules.py (b ∈ [0, 5], c ∈ [t_first − W/2, t_last + W/2], d ∈ [0.3, 2W], a ∈ [−2, 2],
  W = max(t_last − t_first, 1)); implemented by returning NaN outside the bounds (ImageJ's Minimizer treats NaN as
  "outside the allowed region"). 15 starts (5 t0 × 3 τ, as in candidate_rules.py); the lowest-SSE fit is kept.

### 3.10 presets.json
- `sachet {psf_sigma_px, line_length_min}`: SACHET contour-tracker settings written to seeds.csv (see 3.7), separate from
  the detection `psf_sigma_px`.
- Additional keys beyond section 1: `target_pixel_um` (for bin_factor "target"), `psf_sigma_um` (used when psf_sigma_px is
  "auto": psf_sigma_px = psf_sigma_um / analysis_pixel_um), `trackmate.subpixel_localization`, `trackmate.max_frame_gap`,
  `trackmate.gap_closing_max_distance_x_radius`, `trackmate.cellpose {model, diameter_x_radius, use_gpu, simplify_contours}`,
  `rules {amp_sd_factor, min_r2, df_min, pref_len, ring_sigma_factor, require_ring_resolvable}`,
  `readout {annulus_in_um, annulus_out_um, halfmax_window_px}`,
  `crop {crop_um, crop_max_um, pad_frames, num_angles, line_length_min}`, `flags {step_tau_frames, jump_at_midpoint_px}`.
- `quality_threshold`: `"otsu"` (Otsu on the histogram of all spot qualities = TrackMate "auto"), `"otsu_log"` (Otsu on
  log(quality); robust when a few very bright spots dominate, used by the airyscan preset) or a number.
- `detection_mode` (`"spot"` | `"ring"`; missing = `"spot"`) and the `ring {...}` block, see 3.11.
- Linking distances are multiples of object_radius_um (LINKING_MAX_DISTANCE = linking_max_distance_x_radius × object_radius_um).

### 3.11 Detection modes: spot and ring (script 1 version 1.2.0)
Selected per preset (`detection_mode`) or in the dialog (`Detection mode`: preset | spot | ring; recorded in run_log.json
`detection_mode`, `overrides`). `spot` (camera, deconvolved_widefield) is the version-1.1.0 behaviour, unchanged (DV Cell2:
identical tracks.csv rows and candidates.csv, 19 candidates). `ring` (airyscan) is for resolved hollow rings:

1. **Ring-filled detection image** (`ring.fill_method`): `annulus` (default) = max over `annulus_radii_um` of the correlation
   of the summed normalised image with a zero-mean ring template (Gaussian wall of radius R0 and s.d. `annulus_width_px`,
   minus its mean over the disc d ≤ R0 + `annulus_pad_px`, unit absolute sum), clipped at 0 — a Hough-like map with a blob at
   every ring centre; `closing` = grey-scale closing with a disc of `fill_radius_um`; `fillholes` = grey-scale hole filling
   (reconstruction by erosion from the border, 4-connected); `gaussian` = Gaussian σ = `gaussian_x_radius` × object radius;
   `none`. Optional `post_sigma_um` Gaussian. TrackMate LoG then runs at `object_radius_um` on this image.
   Why: on the Airyscan data the LoG maximum of an unfilled ring sits on the ring wall, ~4 px from the centre (A002).
2. **Ring radius and centre** per detection: radial profiles along `n_rays` rays from the TrackMate position on the UNFILLED
   summed image (bilinear sampling, r = `r_min_px` … `r_max_um`, step `r_step_px`); per-ray peak radius; R = median. If
   `refine_centre`, the centre moves once to the mean of the inlier peak points (|r − R| ≤ 0.4 R; shift ≤
   `max_centre_shift_x_radius` × R) and R is re-measured there. A filled blob gives R ≈ `r_min_px`.
3. **Band radius**: median of the per-detection R over ± `radius_smooth_frames` frames of the same track.
4. **Band read-out**: channel mean over pixels with |d − R| ≤ `band_halfwidth_px` (d = distance of the pixel centre from the
   refined centre; for R ≤ hw the band is the disc d ≤ R + hw); background = median over
   R + hw + annulus_in < d ≤ R + hw + annulus_out (preset `readout`, 0.3–0.8 µm), excluding the discs d ≤ R_o + hw of all
   spots of that frame (including itself); empty if < 5 pixels.
5. `ring_resolvable` (and the PUNCTUM flag) in ring mode: median ring radius ≥ `ring.ring_sigma_factor` (2.0) × psf_sigma_px,
   because the ring radius is a ridge radius, not an outer half-maximum radius. The rules themselves are unchanged.
