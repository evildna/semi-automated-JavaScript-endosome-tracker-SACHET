# Test report — Stage-1 track (SACHET_1_Find_Candidates, SACHET_4_Export_Events, FORMATS.md, presets.json)

Date 2026-09-27. Fiji (jaunch launcher `/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64`, ImageJ 1.54p,
TrackMate 7.14.0, Jython 2.7.4), 10-core Mac, all runs headless (`--heap 8g -Djava.awt.headless=true`, no `--headless`).
Raw data were only read. Everything below was produced by the scripts in `scripts/` and the test drivers in `test/`.

## Scope and deviations (read first)
- **Design change applied.** Script 3 of the original plan (Export_Crops) became `SACHET_4_Export_Events.py`
  (events/ + events_raw/). Script 1 also writes `prerun_crops/`.
- **Coordinate convention changed in revision 3** after the review track measured SACHET's output convention. seeds.csv now uses
  pixel indices, not ImageJ ROI +0.5 (FORMATS.md §3.2). All outputs in `test/run_Cell2` and `test/run_Cell1-3` were regenerated
  with scripts version 1.1.0 by `test/run_chain_stage1_track.sh`.
- **Fake review decisions.**
  - Cell2 main chain: the review track's scripted `run_Cell2/review/review_decisions.csv` (C008 and C014 accepted, M001 added,
    C002 unsure, C001 rejected).
  - Cell2 top-3 test: `run_Cell2/review_stage1test/review_decisions_top3.csv` (C001–C003 accept, C004 unsure) → `events_top3test/`.
  - Cell1-3: SACHET 1 found **0 candidates**, so "accept the top 3" was impossible. Instead, one user-added event (M001) was placed at
    the prototype's Airyscan candidate A002, with the prototype seed at frame 0 (`run_Cell1-3/review_stage1test/review_decisions_added.csv`).
    A first version seeded M001 on the LoG spot at frame 6; SACHET tracked 0 frames from that seed (see §5).
- **Extra run.** Cell2-2-Z (Airyscan) was added to test whether the prototype candidate A001 is recovered.
- **TrackMate-Cellpose is not installed** in this Fiji, so the Cellpose detector path is implemented but **untested**
  (the "not installed" message path is the only one exercised).
- **Interactive menu mode** of scripts 1 and 4 was not tested: there is no display in this sandbox. Both scripts only use
  `#@` parameters and show the map at the end when not headless.

## 1. Rules port — identical traces give identical decisions
`test/verify_rules/verify_rules_fiji.py` executes the RULES block of SACHET_1 verbatim on the prototype's own traces
(`Pipeline_realdata/DV/tracks/perframe_trackmate_Cell2.csv`: R, G, eq_radius_hm_px). It compares the results with the prototype
output `trackscores_trackmate.csv`. Output: `verify_summary_Cell2.txt`, `rules_comparison_Cell2.csv`.

| metric | result |
|---|---|
| tracks / tracks fitted (≥ 8 frames) | 1284 / 414 |
| candidate decision identical | **414 / 414** (19 candidates in both) |
| partial identical | 414 / 414 |
| ring_resolvable identical | 1284 / 1284 |
| reject-reason set identical | 340 / 414: all 74 differences are tracks with an exactly flat fit (R² = 0 in one channel), where the sign of a ~0 change ("direction") or a meaningless t0 ("no_midpoint_no_df") is numerically arbitrary; every such track fails R² and amplitude in both implementations |
| candidates: score / t0 | max \|Δscore\| 1e-5; \|Δt0\| ≤ 0.007 frames |
| runtime | 19.6 s with 8 threads (134 s serial; serial and threaded results identical) |

Fit implementation: ImageJ CurveFitter custom macro formula `y = a + b*(0.5 ∓ atan((x-c)/d)/PI)` (a = off, b = A, c = t0, d = τ).
It uses the prototype's bounds, which return NaN outside the box, and its 15 starts. A < 1e-6 is snapped to the bound 0.

## 2. SACHET_1 on Cell2_R3D_D3D.tif (deconvolved_widefield) vs the Python prototype
Preset: MIP over 12 z, bin 1 (129 nm), LoG radius 0.4 µm, Otsu quality threshold, linking 0.4 µm, gap closing 0.8 µm / 2 frames.

| quantity | Fiji SACHET_1 | Python prototype (TrackMate front end) |
|---|---|---|
| raw spots / Otsu threshold | 96 927 / 0.06411 | 96 927 / 0.064111 |
| spots after threshold / in tracks / tracks | 11 681 / 9 445 / 1 284 | 11 681 / 9 445 / 1 284 |
| tracks ≥ 8 frames | 414 | 414 |
| per-detection read-out | median \|ΔR_net\| 3·10⁻⁵, r = 1.0000000 (float precision); half-max radius median \|Δ\| 2·10⁻⁵ px, p95 0.06 px | — |
| candidates | **19** (5 partial, 0 ring-resolvable) | 19 (5 partial, 0 ring-resolvable) |
| same tracks | **19 / 19** | |
| `candidate_index.csv` Cell2 entries from the TrackMate front end (trackmate + both) found within 1 µm with overlapping frames | **19 / 19** (mean distance 0.00 µm) | 19 |
| Cellpose-only entries of `candidate_index.csv` | 0 / 8 (different front end; expected) | 8 |

Files: `run_Cell2/compare_prototype_summary.json`, `compare_prototype_candidates.csv`, `compare_fiji_candidates_vs_prototype.csv`
(script `test/compare_prototype_Cell2.py`). TrackMate track ids are not stable between runs, so tracks were matched through
identical detections.

Divergences:
1. **Frame interval.** Fiji reads 9.9944 s from the metadata; the prototype used the nominal 10 s. Seconds values differ by 0.06 %.
2. **Annulus geometry** (fixed). The first version approximated the annulus as r + 0.3 µm < |p − c| ≤ r + 0.8 µm. That shifted
   backgrounds by a median of 2 counts and produced one extra candidate (a borderline amp_G track). The final version uses the exact
   distance to the nearest disc pixel, i.e. the prototype's distance transform, and reproduces the prototype.
3. **Flags.** STEP-LIKE 14, RAB7-BEFORE-RAB5 10, PARTIAL 5, JUMP-AT-MIDPOINT 3, PUNCTUM 19 (all candidates).

Runtimes (s): open 0.2, preprocess 0.2, save images 0.7, TrackMate detection 3.1, tracking 0.8, read-out 5.4, classification 17.5,
map 0.3, prerun crops 0.1; **total 28.3 s** (34 s wall including JVM start). The prototype took 1.7 s preprocessing,
5.0 + 0.8 s TrackMate, 5.2 s read-out, 48.1 s classification.

## 3. SACHET_1 on Airyscan (Cell1-3-Z.tif; extra: Cell2-2-Z.tif)
Preset: Gaussian σ 1.5 px on every raw plane, z-MIP, 3 × 3 sum binning (127.7 nm), LoG radius 0.6 µm, linking 0.9 µm, gap 3 frames.

| file | raw spots | tracks | tracks ≥ 8 | candidates | runtime (script / wall) | prototype (Cellpose + watershed front end) |
|---|---|---|---|---|---|---|
| Cell1-3-Z | 1 273 | 62 | 21 | **0** | 4.4 s / 10 s | 92 tracks, 33 ≥ 8, 1 candidate (A002) |
| Cell2-2-Z | 1 205 | 26 | 13 | **0** | 3.4 s / 9 s | 85 tracks, 27 ≥ 8, 1 candidate (A001) |

**Why 0 candidates.** The prototype's Airyscan front end was not TrackMate. It used Cellpose masks plus a watershed fallback,
and read out over the object mask. Here the read-out is a fixed disc of the LoG radius at the LoG centre.
- **A002 site (Cell1-3).** The object IS tracked: Fiji track 8, frames 0–16, 0.6–0.8 µm from the prototype track in all settings.
  Its disc traces are flat (R² = 0 for both channels). The best Cell1-3 track (9 frames) fails only amp_R (0.66 < 3 × 0.27).
  The prototype itself flagged A002 as "STEP-LIKE: check identity switch" (τ at the bound, 4 px centroid jump).
- **A001 site (Cell2-2).** No Fiji track lies within 1 µm of A001 with the preset threshold. A001 was a partial event at the start
  of the recording.

**Sensitivity check** (`test/dev/airy_sweep/sweep.csv`, `sweep_vs_prototype.csv`): LoG radius 0.4/0.6/0.8 µm × quality
threshold Otsu or Otsu/2.

| setting | Cell1-3 candidates | Cell2-2 candidates |
|---|---|---|
| r 0.6, Otsu (preset) | 0 | 0 |
| r 0.6, Otsu/2 | 1 | 0 |
| r 0.4, Otsu/2 | 2 | 1 |
| r 0.8, Otsu | 1 | 0 |
| r 0.8, Otsu/2 | 1 | 1 |

In all settings **none of the new candidates is A002, A001 or one of the prototype near-miss events** (N012, N018, N014).
All of them are PUNCTUM and most are STEP-LIKE + JUMP-AT-MIDPOINT. A preset change therefore does not recover the prototype
events, and **the airyscan preset was kept**. This result is provisional: it rests on 2 cells and 12 settings. For Airyscan
data, events of interest should be expected to come from the reviewer ("add missed event", M###) or from the optional Cellpose
detector.

## 4. SACHET_4_Export_Events
`test/check_events.py` → `test/check_events_results.csv`:

| check | result |
|---|---|
| events/<id>.tif equals the analysis_image crop | 9/9 events exact |
| events_raw size = box × bin factor, raw pixel size | 9/9 (DV 47×47 at 0.129 µm; Airyscan 141×141 at 0.04257 µm) |
| DV (bin 1, σ 0): raw event = analysis event | max relative difference 0 |
| Airyscan with raw Gaussian (`events_gausscheck`): 3 × 3 sum-binned raw event = analysis event | max relative difference 1.5·10⁻⁷, so the box mapping is correct |
| Airyscan without Gaussian (default events_raw) | differs by up to 11 % from the analysis event: unsmoothed native data, expected |
| seeds inside crop / frames | 9/9 |
| raw seed formula `raw = (analysis + 0.5)·b − 0.5` | e.g. Cell1-3 M001 (21.15, 22.75) → (64.45, 69.25) |

Other behaviour checked:
- **Seed sources.** C014: user (moved +1 px). M001: user (added). C001 (top-3 test): SACHET pre-run contour centre. The rest came
  from the detector because their pre-run tracked no frame.
- **Filtering.** 'unsure' is exported only with `include_unsure`. When a candidate appears several times in the decisions file,
  the last row wins.
- **Logging.** run_log.json receives `stage4_export_events`.
- **Runtime.** 0.4 s per run for 1–4 events (6 s wall including JVM).

## 5. Closing the chain (scripts 1 → 2 → 3 → 4 → 5, `test/run_chain_stage1_track.sh`)
Wall times per stage:

| cell | S1 | S2 | S3 | S4 | S5 |
|---|---|---|---|---|---|
| Cell2 | 34 s | 9 s | 16 s | 6 s | 7 s |
| Cell1-3 | 10 s | 5 s | 5 s | 6 s | 6 s |

- **Pre-run (Cell2, pixel-index seeds).** 2/19 candidates were tracked for ≥ 80 % of their frames from the seed on: C006 (14 of 15 crop frames, i.e. every frame after the seed) and C013 29/29.
  The card of C013 shows the contour on every frame.
- **Detailed SACHET, unattended, on exported events.**
  - Cell2: C008 0 frames, C014 1 frame, M001 3 frames.
  - Cell1-3: M001 at the A002 site with seed at frame 0, LINE_LENGTH 16, PSF 2.0 → **28/28 frames**. Median contour radius
    0.71 µm; Rab5 shows no fall (A = 0), Rab7 R² 0.04.

**Seed sensitivity** (`run_*/sachet_seedtest/seed_sensitivity_summary.csv`; the same event with the seed shifted by ±0.5 px):

| event | seed −0.5 | seed (index) | seed +0.5 |
|---|---|---|---|
| Cell2 C008 | 0 | 0 | 16 |
| Cell2 C014 | 0 | 1 | 0 |
| Cell2 M001 | 3 | 3 | 0 |
| Cell1-3 M001, LoG seed at frame 6 | 0 | 0 | 0 |

With the prototype seed at frame 0 (Cell1-3 M001): L16/P2.0 → 28 frames, L20/P2.0 → 28 frames, L14/P1.49 (old rule values) → 9 frames.

Interpretation:
- The DV candidates are sub-resolution puncta: radius 1.5–3.1 px, all PUNCTUM. On them SACHET's outcome flips with a 0.5 px change
  of the seed. This is a property of these objects, not evidence for either seed convention.
- On the Airyscan ring, the start frame and the ring-centre seed matter. The new SACHET settings (LINE_LENGTH ≥ 16, PSF_SIGMA 2.0)
  are needed.

## 6. Fixes made during testing
1. **Headless JVM did not exit** after any run that used ImageJ GaussianBlur (Airyscan preset). ImageJ's shared
   `ThreadUtil.threadPoolExecutor` keeps non-daemon threads alive. Scripts 1 and 4 now shut it down in a `finally:` block,
   headless only.
2. **CSV line endings** set to `\n`.
3. **Map legibility.** Label backgrounds were added and partial boxes are drawn in red-orange.
4. **Exact annulus** (see §2).
5. **Pixel-index seeds**, with the contour centre taken without a 0.5 shift (see §5 and FORMATS.md §3.2).
6. **SACHET PSF_SIGMA / LINE_LENGTH minimum** now come from the preset `sachet` block (airyscan 2.0 / 16; DV 1.25 / 13).
