# SACHET Pipeline for Fiji (v1.0)

SACHET (Seeded Adaptive Contour & Hollow Endosome Tracking) follows **one endosome at a time**. It fits a contour to the
endosome membrane in every frame and measures the membrane-restricted Rab5 and Rab7 intensities, the contour, and the
kinetics of the Rab5→Rab7 conversion (τ, midpoint t0, lag). This package puts SACHET inside a five-step Fiji workflow.
A population tracker (TrackMate) proposes conversion candidates in the whole cell. SACHET pre-measures each one. A person
reviews every candidate on a decision card. Only the accepted, isolated events then get the detailed interactive SACHET
analysis.

SACHET is **not a high-throughput tool**. It is for mid/low-throughput, high-resolution measurement of molecular events on
the vesicle membrane. In crowded vesicular trafficking, conversion events are hard to identify automatically, so most
candidates are rejected at review. That is expected, not a failure of the pipeline.

## The five steps (Plugins ▸ SACHET)

| # | Script | What it does | Main output |
|---|---|---|---|
| 1 | `SACHET_1_Find_Candidates` | TrackMate (spot mode for puncta, ring mode for resolved rings) tracks every endosome in the cell; arctan fits + rules pick Rab5→Rab7 candidates | `candidates.csv`, `candidates_map.png`, `prerun_crops/` |
| 2 | `SACHET_2_PreRun_SACHET` | Unattended SACHET on every candidate crop | `sachet_prerun/` |
| 3 | `SACHET_3_Review_Candidates` | One decision card per candidate: accept / reject / unsure, comment, adjust crop/seed, add missed events, resume | `review/review_decisions.csv`, `review/cards/` |
| 4 | `SACHET_4_Export_Events` | Accepted events → SACHET-ready crops and native-resolution crops | `events/`, `events_raw/` |
| 5 | `SACHET_5_Detailed_SACHET` | Interactive SACHET (re-seeding, frame correction) + arctan kinetics | `sachet/sachet_summary.csv`, `sachet/results_combined.csv` |

`SACHET_Endosome_Tracking_pipeline.js` is the corrected, parameterised SACHET script (it fixes the intensity-normalisation
order of the public script). Steps 2 and 5 call it, and it also runs as a menu command on its own. `sachet_run_lib.py` is a
shared library, not a command.

## Install

1. Fiji with TrackMate (tested: ImageJ 1.54p, TrackMate 7.14.0, Jython 2.7.4, macOS arm64).
2. Copy the SACHET contour plugin `Demo_Plugins-0.1.0-SNAPSHOT.jar` into `Fiji.app/plugins/`. This jar is currently
   distributed **binary-only**; its source is being located.
3. Copy the *contents* of `scripts/` and `presets/presets.json` into `Fiji.app/scripts/Plugins/SACHET/`, then restart Fiji.
4. Optional, **untested**: TrackMate-Cellpose (update site) plus a Python environment with cellpose.

## Quick start

1. *Plugins ▸ SACHET ▸ SACHET 1 Find Candidates*: choose the image, an empty run folder and the preset
   (`deconvolved_widefield`, `airyscan` or `camera`).
2. *SACHET 2 PreRun SACHET* on the run folder (mode `unattended`).
3. *SACHET 3 Review Candidates*: enter your initials, then decide on each card. You can stop at any time and resume later.
4. *SACHET 4 Export Events*.
5. *SACHET 5 Detailed SACHET* (mode `interactive`): re-seed when the contour is lost, correct frames, and read
   `sachet/results_combined.csv`.

Full instructions: [docs/USER_GUIDE.md](docs/USER_GUIDE.md) · File formats: [docs/FORMATS.md](docs/FORMATS.md) ·
Stages 2/3/5 in detail: [docs/REVIEW_AND_SACHET.md](docs/REVIEW_AND_SACHET.md).

**Status (27 Sep 2026).** The full chain has been tested headless on one DeltaVision and seven Airyscan cells. The
interactive review window and interactive SACHET have **not yet been run on a display**. See the first-session
checklist in the user guide.
