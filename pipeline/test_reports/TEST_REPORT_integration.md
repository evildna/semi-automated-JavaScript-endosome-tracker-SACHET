# Integration test report — Fiji SACHET pipeline on the real test data (ring mode for Airyscan)

Date 2026-09-27. Fiji `/Applications/Fiji/Fiji.app` (jaunch `fiji-macos-arm64`, ImageJ 1.54p, TrackMate 7.14.0, Jython 2.7.4),
10-core Mac, 32 GB, all runs headless (`--heap 8g -Djava.awt.headless=true`; contour plugin jar via `--class-path`).
Raw data (`SACHET_TestCrowededRealData/`) were only read. Everything here is in `test/integration/` and was produced by the
scripts in `scripts/` (SACHET_1 v1.2.0, SACHET_3 v1.0.1, others unchanged) and the drivers listed in section 7.

## Scope and deviations (read first)
- **Scripted, not human, review.** "Accept the top 3 per Airyscan file" = `review_scripted/review_decisions_top3.csv`
  (reviewer `SCRIPTED_TEST`). Only 7 Airyscan candidates exist in total (0–2 per file), so every candidate was accepted
  (7 events, not 21); Cell1-4-Z and Cell2-1-Z have none and exported 0 events.
- **Contact overview has 7 cards, not ~12**, because there are only 7 Airyscan candidates.
- **No interactive test.** The sandbox has no display; the review window of script 3 and interactive script 5 were not run.
  Script 5 ran `unattended` (no re-seeding) — its fits are plumbing checks, not kinetic measurements.
- **Tuning** used only preset-level keys and only Cell1-3-Z and Cell2-2-Z (68 runs, two grids); the five other files are
  held out. The candidate RULES were not touched (thresholds identical to the prototype). With 1 prototype candidate per
  tuning file, the tuning signal is thin; all recovery numbers are **provisional**.
- **Reference = the Python prototype**, whose own four candidates were all flagged "STEP-LIKE: check identity switch";
  recovering them is not evidence of correctness, and missing them is not evidence of error.
- **Cellpose detector untested** (TrackMate-Cellpose not installed).
- The "tracked ≥ 8 frames" match (mean centre distance ≤ 1 µm over shared frames, ≥ 1 shared frame) is lenient: median
  0.64 µm; only 11/24 reference events match within 0.5 µm; 3 (N010, N017, N019) match at > 0.9 µm.

## 1. What changed in script 1 (v1.2.0) — `detection_mode` 'spot' | 'ring'
- Preset key `detection_mode` (+ dialog override "Detection mode": preset/spot/ring). camera, deconvolved_widefield = `spot`;
  airyscan = `ring`. Spec: FORMATS.md 3.11.
- **(a) Ring detection.** The summed normalised channels are converted into a ring-filled detection image; TrackMate LoG
  then runs at `object_radius_um` on it. Five fill methods are implemented (`annulus`, `closing`, `fillholes`, `gaussian`,
  `none`). Preset default `annulus`: max over R0 = 0.38/0.51/0.64 µm of the correlation with a zero-mean ring template
  (Hough-like centre map). Diagnosis that motivated it: on Cell1-3 the LoG maximum of the unfilled ring A002 sits on
  the wall, ~4 px from the centre, in every frame (`dev/r1_Cell1-3/diag_A002.png`); closing with 0.5 µm merged the
  crowded field into a plateau (`dev/r1_Cell1-3/diag.png`).
- **(b) Ring-band read-out.** Per detection: radial-profile peak along 20 rays (unfilled image, 1 px … 1.1 µm, step 0.5 px),
  median = ring radius; one centre refinement to the mean of the inlier peak points; radius median-smoothed over ±2 frames
  along the track; channel mean over |d − R| ≤ 2 px; background = median of the 0.3–0.8 µm annulus outside the band,
  other spots' discs excluded. tracks.csv gains `x_det, y_det, radius_raw_px, n_band, n_annulus` in ring mode.
  `ring_resolvable`/PUNCTUM in ring mode uses ring radius ≥ 2 σ_PSF (ridge radius, not outer half-max radius).
- **New quality rule `otsu_log`** (Otsu on log quality). The linear Otsu threshold on the ring-map qualities of Cell2-2 kept
  only ~25 spots in 60 frames. In the final runs `otsu_log` keeps 60–82 % of the raw spots, i.e. it is a weak filter.
- **(c) Spot mode unchanged.** DeltaVision Cell2 (`run_Cell2_DV`): tracks.csv rows (9 445) and candidates.csv (19) are
  **identical** to the v1.1.0 run `test/run_Cell2` (compared ignoring TrackMate's run-dependent track ids);
  analysis/detection images have identical md5.
- **Bug fixed (rules block):** ImageJ CurveFitter's macro interpreter occasionally threw a Java NullPointerException
  ("this.pgm is null") under parallel fitting. Java exceptions escape `except Exception` in Jython and aborted the run
  (2 of the first 40 tuning runs). Each start is now retried up to 3 times; worker errors also catch `Throwable`.
  `verify_rules` re-run after the fix: **414/414 identical decisions, 19/19 candidates**, 340/414 identical
  reject-reason sets (same as before; `verify_rules_Cell2.csv`).
- **Final airyscan preset** (tuned): ring `annulus`, LoG radius 0.45 µm, `otsu_log`, linking 0.9 µm, gap closing
  1.8 µm / 3 frames (the prototype's 7-px search), band ±2 px. Preset tuning table: `tune/tuning_summary.csv`.
  Baseline (v1.1.0 disc read-out, LoG 0.6 µm, Otsu): 0 candidates on both tuning files.

## 2. Per-file results of script 1

| file | set | mode | tracks | tracks ≥ 8 fr | candidates | prototype cand. → Fiji cand. | prototype cand. tracked ≥ 8 | near-misses → cand. | near-misses tracked ≥ 8 | S1 script / wall (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| Cell1-3-Z | tuning | ring | 101 | 57 | 2 | A002 → – | 1/1 | 0/2 | 2/2 (N012, N018) | 6.7 / 12 |
| Cell2-2-Z | tuning | ring | 86 | 59 | 2 | **A001 → C002** | 1/1 | 0/1 | 1/1 (N014) | 7.2 / 13 |
| Cell1-1-Z | held-out | ring | 217 | 135 | 1 | – (none) | – | 0/2 | 2/2 | 12.9 / 19 |
| Cell1-2-Z | held-out | ring | 389 | 238 | 1 | A004 → – | 1/1 | 0/14 | 14/14 | 24.1 / 30 |
| Cell1-4-Z | held-out | ring | 38 | 22 | 0 | – (none) | – | 0/1 | 1/1 | 2.8 / 8 |
| Cell1-5-Z | held-out | ring | 59 | 36 | 1 | **A003 → C001** | 1/1 | – | – | 4.1 / 10 |
| Cell2-1-Z | held-out | ring | 141 | 83 | 0 | – (none) | – | – | – | 9.2 / 15 |
| **Airyscan total** | | | 1 031 | 630 | **7** | **2/4** (1 tuning, 1 held-out) | **4/4** | **0/20** | **20/20** | |
| Cell2_R3D_D3D (DV) | – | spot | 1 284 | 414 | **19** (identical to v1.1.0) | | | | | 28.9 / 35 |

Files: `integration/stage1_airyscan_summary.csv`, `stage1_prototype_matching.csv` (per reference event: matched Fiji track,
distance, shared frames, and the prototype's `candidate_rules.py` re-applied to the Fiji trace for the reject reasons).

Why the other two prototype candidates and all 20 near-misses are not candidates:
- **A002.** The Fiji track (22) follows the object for 17/19 prototype frames at 0.23 µm but continues to frame 31 onto a punctum
  (ring radius drops from 5 px to 1 px after frame 22). Its max-normalised band traces are then flat: Rab5 and Rab7 R² ≈ 0.
  The prototype mask mean included the Rab7-filled lumen, which the band excludes. The prototype card itself flags an identity switch.
- **A004** fails amp_G/r2_G (Rab7 R² 0.01 on the band).
- **Near-misses:** 20/20 are tracked, but all fail amplitude/R² on the band traces (most also "direction"). Prototype trace
  statistics on whole-mask means do not transfer to band means.
- The seven Fiji candidates: 5/7 PUNCTUM (ring radius < 2.98 px), 6/7 STEP-LIKE, 5/7 JUMP-AT-MIDPOINT. A003 is a filled blob
  on the prototype's own card (ring radius 1.0 px here, correctly PUNCTUM). A001's Fiji track spans 60 frames vs the
  prototype's 10.
- The ring radius is a ridge radius of hollow objects; it does not correlate with the prototype's mask radius (r = 0.03 over
  the 24 reference events), because most of those objects are filled on the summed image.

## 3. Script 4 (export) on the scripted review — `check_events_integration.csv`
7 events (all Airyscan candidates) exported; all checks pass for **7/7**:
events/<id>.tif equals the analysis-image crop exactly; events_raw/<id>.tif is exactly the raw file (Rab5, Rab7; z-maximum;
no smoothing) over box × 3 (141 × 141 px; 138 × 141 for Cell1-5, whose analysis image is only 46 px high); raw pixel 0.04257 µm;
seeds inside the crop; raw seed = (seed + 0.5)·3 − 0.5; seeds.csv / export_log.csv / mapping.csv row counts agree.
Seed source: 4 from the SACHET pre-run contour, 3 from the detector (pre-run tracked no frame). Cell1-4/Cell2-1: empty tables,
no error. Runtime 0.1–0.5 s per run (5–7 s wall).

## 4. Script 2 (pre-run) and script 3 (cards)

| file | event | crop frames | tracked frames | tracked_fraction | lost_at_frame (analysis frame) | SACHET DRIFT | pre-run R² Rab5 / Rab7 |
|---|---|---|---|---|---|---|---|
| Cell1-3-Z | C001 | 27 | 0 | 0.00 | 38 | – | – |
| Cell1-3-Z | C002 | 43 | 1 | 0.03 | 23 | – | – |
| Cell2-2-Z | C001 | 22 | 12 | 0.71 | 55 | no | 0.10 / 0.00 |
| Cell2-2-Z | C002 (A001) | 60 | 0 | 0.00 | 0 | – | – |
| Cell1-1-Z | C001 | 18 | 13 | **1.00** | never | **yes, 7/8 shared frames** | 0.00 / 0.00 |
| Cell1-2-Z | C001 | 28 | 23 | **1.00** | never | **yes, 9/21 shared frames** | 0.92 / 0.00 |
| Cell1-5-Z | C001 (A003) | 22 | 0 | 0.00 | 0 | – | – |

Summary: 7 pre-runs; 4 tracked ≥ 1 frame; **2 tracked ≥ 80 %**; 3 lost at the seed frame; **SACHET DRIFT on 2/7** (both fully
tracked ones; Cell1-1 C001: SACHET contour 1034 nm vs detector ring 271 nm, i.e. it locked onto a neighbouring large ring).
All 3 zero-frame failures are PUNCTUM candidates (SACHET needs a ring). Pre-run 0.9–1.6 s per file (5–7 s wall).
Cards: 7 rendered headless without error, 1.0–2.5 s per file. `cards_index.csv` now also carries the full card flag list
(`card_flags`); the PUNCTUM wording now states the factor actually used (2 σ_PSF in ring mode, 3 in spot mode).
Figures (`integration/cards_examples/`): `contact_overview_airyscan.png` (all 7 cards), and full-size examples:
closest to accept-looking `example_accept_looking_Cell1-2-Z_C001.png` (23/23 frames, Rab5 falls R² 0.92, but Rab7 does not rise
on the contour and DRIFT 9/21), drift/jump `example_drift_jump_Cell1-1-Z_C001.png`, punctum `example_punctum_Cell1-5-Z_C001_A003.png`,
pre-run failure `example_prerun_failure_Cell2-2-Z_C002_A001.png`. None of the 7 would plausibly be accepted as a clean
Rab5→Rab7 conversion by the card criteria.

## 5. Script 5 (detailed SACHET, unattended) on the 7 exported events

| event | frames | τ Rab5 (s) | R² Rab5 | τ Rab7 (s) | R² Rab7 | lag (s) | R² ≥ 0.5 |
|---|---|---|---|---|---|---|---|
| Cell1-3 C001 / C002 | 0 / 1 | – | – | – | – | – | no |
| Cell2-2 C001 | 12 | 3.0 (bound) | 0.07 | 3.1 | 0.00 | +110 | no |
| Cell2-2 C002 (A001) | 0 | – | – | – | – | – | no |
| Cell1-1 C001 | 6 | 11.7 | **0.95** | 11.7 | 0.00 | +135 | Rab5 only (6 frames) |
| Cell1-2 C001 | 23 | 133 | **0.95** | 11.7 | 0.00 | −722 | Rab5 only |
| Cell1-5 C001 (A003) | 0 | – | – | – | – | – | no |

**No event has R² ≥ 0.5 in both channels; 2/7 in Rab5 only.** On every tracked event the Rab7 contour trace does not rise
(the rising fit sits at A = 0; on Cell1-2 C001 Rab7 falls together with Rab5, `run_Cell1-2-Z/sachet/C001/trace.png`).
Stage 5 on Cell1-1 C001 tracked 6 frames, the pre-run 13: the stage-5 seed (pre-run contour centre) differs from the
pre-run seed (detector). Runtime 0.7–1.7 s per file (5–7 s wall).

**Seed sensitivity** (`seed_sensitivity_summary.csv`; stage 5 re-run with the seed ±0.5 px in x or y, separate folder
`seedtest/`): frames tracked idx / x−0.5 / x+0.5 / y−0.5 / y+0.5 = Cell1-1 C001 6/13/13/13/6; Cell1-2 C001 23 in all;
Cell2-2 C001 12 in all; Cell1-3 C001 0/0/0/0/1; the 3 others unchanged (0 or 1). One of 7 events flips by a factor 2.

## 6. Runtimes (s; `runtimes_integration.csv`) — script-internal / wall incl. JVM start

| file | S1 | S2 | S3 | S4 | S5 |
|---|---|---|---|---|---|
| Cell1-3-Z | 6.7 / 12 | 0.9 / 6 | 1.3 / 7 | 0.3 / 6 | 0.9 / 6 |
| Cell2-2-Z | 7.2 / 13 | 1.6 / 7 | 2.5 / 8 | 0.3 / 7 | 1.7 / 7 |
| Cell1-1-Z | 12.9 / 19 | 1.3 / 7 | 1.0 / 7 | 0.3 / 6 | 1.1 / 6 |
| Cell1-2-Z | 24.1 / 30 | 1.5 / 7 | 1.2 / 8 | 0.5 / 6 | 1.5 / 7 |
| Cell1-4-Z | 2.8 / 8 | 0.0 / 5 | 0.0 / 6 | 0.1 / 5 | 0.0 / 5 |
| Cell1-5-Z | 4.1 / 10 | 0.8 / 6 | 1.2 / 7 | 0.2 / 6 | 0.7 / 6 |
| Cell2-1-Z | 9.2 / 15 | 0.0 / 5 | 0.0 / 6 | 0.1 / 6 | 0.0 / 5 |
| Cell2 DV (spot) | 28.9 / 35 | – | – | – | – |

Script 1 on Airyscan is dominated by classification (1.6–18.6 s, 58–77 % of the script time). The ring read-out takes 0.3–2.2 s.
Previous v1.1.0 totals: 4.4 s (Cell1-3), 3.4 s (Cell2-2). Ring mode finds ~3–5× more tracks ≥ 8 frames (57 vs 21, 59 vs 13), which is
where the extra time goes. The complete chain for all 7 Airyscan files runs in ≈ 5 min wall, most of it JVM starts.

## 7. What works / what does not / known limitations
Works:
- Ring mode finds ring-centred detections and tracks every prototype candidate and near-miss for ≥ 8 frames.
- It proposes 7 Airyscan candidates where v1.1.0 proposed 0, including A001 and the held-out A003.
- Spot mode reproduces v1.1.0 exactly.
- The full chain 1 → 2 → 3 → 4 → 5 runs headless on all 7 Airyscan files without error.
- The export geometry is exact (raw crops identical to the raw file).

Does not work / open:
- Recovery of the prototype's events is partial (2/4 candidates, 0/20 near-misses).
- The candidates are mostly puncta and identity-switch-like: the fixed rules on whole-track, max-normalised band traces reject
  most ring tracks, and long TrackMate tracks mix objects (A002).
- SACHET pre-runs fail on puncta and drift on crowded rings.
- Unattended stage 5 gives no two-channel fit with R² ≥ 0.5.
- The ring radius estimator returns ≈ 1 px for filled objects. That is correct as a hollowness measure, but it makes PUNCTUM the majority flag.

Known limitations:
1. **No interactive test** here (no display). The review window, crop/seed adjustment, add-missed-event, resume and interactive
   re-seeding in script 5 need a first session on a workstation.
2. **Seed sensitivity:** ±0.5 px changes the SACHET outcome for 1/7 Airyscan events (and for 12/30 DV/Airyscan events in the review
   track). Unattended numbers are therefore seed-dependent; operator re-seeding (interactive stage 5) is the intended use.
3. **Cellpose detector untested** (TrackMate-Cellpose not installed); ring mode's read-out would apply to it, the ring fill would not.
4. Tuning on two cells with one prototype candidate each; the held-out result (A003 recovered, A004 not) is one data point each.
5. `otsu_log` is a weak spot filter (keeps 60–82 %). The review burden stays small only because the rules are strict.
6. The CurveFitter race is worked around by retries, not removed; a run that fails 3 retries of one start treats that
   start as failed (never observed).

Drivers (all in `test/integration/`): `fiji_run.sh` (launcher), `run_stage1_all.sh` (S1 on 8 files + verify_rules),
`tune.py` (preset grids g1/g2, tuning files only), `compare_airyscan.py`, `run_chain_airyscan.sh` (S2 → S3 → scripted review →
S4 → S5), `scripted_review.py`, `check_events_integration.py`, `seed_sensitivity.py`.
