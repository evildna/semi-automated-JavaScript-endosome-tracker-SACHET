# SACHET pipeline — text for the paper (draft, 27 Sep 2026)

Word counts were computed by script (whitespace-separated tokens in the paragraph body, excluding the heading):
Methods **337** / 350, Results **222** / 250, Discussion **111** / 120.
All numbers come from `test/TEST_REPORT_stage1_track.md`, `test/review_track/TEST_REPORT_review_track.md` and
`test/TEST_REPORT_integration.md` (source table at the end).

---

## (i) Methods — Candidate finding, review and SACHET measurement pipeline

Rab5→Rab7 conversion events were identified and measured with a five-step Fiji pipeline (ImageJ 1.54p, TrackMate 7.14.0, Jython 2.7.4, Nashorn 15.6; SACHET Pipeline v1.0, Supplementary Software). (1) Candidate finding. Each two-colour time-lapse was preprocessed with a microscope preset (deconvolved widefield: z-maximum projection at 129 nm pixels; Airyscan: Gaussian σ = 1.5 px on every plane, z-maximum projection, 3 × 3 sum binning to 128 nm; camera: automatic binning), and every endosome in the cell was detected and tracked with TrackMate (LoG detector, linking and gap closing scaled to the object radius). In spot mode (puncta), Rab5 and Rab7 were read in a disc at each detection. In ring mode (resolved rings), the image was first converted into a ring-centre map by correlation with zero-mean ring templates (radii 0.38–0.64 µm), the ring radius was measured along 20 radial profiles, and intensities were read on a ±2 px band around the ring. In both modes, background was the median of a 0.3–0.8 µm annulus. Falling (Rab5) and rising (Rab7) arctan functions were fitted to every track of ≥ 8 frames. A track became a candidate when both fits had R² ≥ 0.5 and amplitudes ≥ 3 residual s.d., and the Rab5 fraction changed by ≥ 0.3. Candidates were flagged for step-like transitions, centroid jumps at a midpoint, reversed order, truncation and sub-resolution size. (2) Pre-run. SACHET was run unattended on a crop of every candidate. (3) Review. For each candidate, a decision card combined whole-cell position, Rab5, Rab7 and merged montages with the SACHET contour, SACHET membrane traces with fits, and centroid-step and contour-radius panels. The reviewer accepted, rejected or deferred the candidate, could correct crop and seed, and could add missed events. (4) Export. Accepted events were saved as SACHET-ready and native-resolution crops. (5) Detailed SACHET. Each accepted event was analysed interactively, with manual re-seeding and frame correction, using the SACHET script with corrected ring-mean normalisation (PSF_SIGMA/minimum LINE_LENGTH 1.25/13 px widefield, 2.0/16 px Airyscan). τ, t0, the Rab5→Rab7 lag and R² came from arctan fits to the membrane traces.

## (ii) Results — pipeline test on crowded cells

We tested the pipeline on one deconvolved widefield (DeltaVision) cell and seven Airyscan cells. In the DeltaVision cell, TrackMate produced 1,284 tracks (414 of ≥ 8 frames) and the rules proposed 19 candidates, identical to a Python prototype, but none was a resolvable ring. In the Airyscan cells, ring mode (preset tuned on two of the seven cells) produced 1,031 tracks (630 of ≥ 8 frames) and 7 candidates (2, 2, 1, 1, 1, 0 and 0 per cell), 5 of them puncta. Unattended SACHET pre-runs tracked ≥ 80% of the frames for 2 of 19 DeltaVision and 2 of 7 Airyscan candidates. Both Airyscan successes had partly drifted onto a neighbouring endosome, and all 3 Airyscan pre-runs lost at the seed frame were puncta. None of the 7 Airyscan candidates showed a clean Rab5→Rab7 conversion on its card, and unattended SACHET gave no event with R² ≥ 0.5 in both channels. Per Airyscan cell, candidate finding took 2.8–24.1 s, the pre-run 0.9–1.6 s, card rendering 1.0–2.5 s, export 0.1–0.5 s and unattended SACHET 0.7–1.7 s; candidate finding took 28.9 s for the DeltaVision cell. Each step added ~5–6 s of Fiji start-up, and the complete chain for the seven Airyscan cells took ~5 min. Review decisions in this test were scripted: interactive review and interactive SACHET have not yet been timed.

## (iii) Discussion — intended use

SACHET is designed for mid- to low-throughput, high-resolution analysis. It measures molecular events on the membrane of one endosome at a time, providing a membrane contour and membrane-restricted intensities that population trackers do not. Identifying the events is a separate problem. In crowded vesicular trafficking, neighbouring endosomes touch and exchange identity within a few frames, so an apparent Rab5→Rab7 switch on a track is often an identity switch or a punctum without a lumen. We therefore delegate identification to a population tracker, which screens every endosome in the cell, and to a human reviewer, who judges each candidate against SACHET's own contour. The high rejection rate at review reflects this difficulty.

---

## Figure caption (schematic)

`figures/Fig_pipeline_schematic.png` / `.svg` (180 mm wide).

**Figure X | Candidate finding, review and SACHET measurement pipeline.** (1) TrackMate tracks every endosome in the whole cell, and arctan rules propose Rab5→Rab7 conversion candidates (example: DeltaVision cell, 19 crop boxes; red-orange = partial). (2) SACHET runs unattended on every candidate (Airyscan Cell1-2-Z C001; cyan = SACHET contour at four time points; Rab5 magenta, Rab7 green). (3) The reviewer decides on each candidate from a decision card (example card for the same candidate). (4) Accepted events are exported as SACHET-ready crops on the analysis grid (128 nm) and as native-resolution crops (42.6 nm). (5) Detailed SACHET with operator re-seeding and frame correction yields τ, t0, lag and R² per event. The trace shown is the unattended test run for the same candidate: Rab5 falls (τ = 133 s, R² = 0.95), and Rab7 shows no rise on the contour (R² ≈ 0). Annotations give counts and script runtimes from the test on one DeltaVision and seven Airyscan cells, excluding ~5–6 s of Fiji start-up per step. Review decisions in the test were scripted.

---

## Source of every number

| Statement | Value | Source |
|---|---|---|
| Software | ImageJ 1.54p, TrackMate 7.14.0, Jython 2.7.4, Nashorn 15.6 | all three reports, headers |
| DV tracks / ≥ 8 frames / candidates | 1 284 / 414 / 19 (19/19 identical to prototype; 0 ring-resolvable) | stage-1 report §2 |
| Airyscan tracks / ≥ 8 / candidates | 1 031 / 630 / 7 (Cell1-3 2, Cell2-2 2, Cell1-1 1, Cell1-2 1, Cell1-4 0, Cell1-5 1, Cell2-1 0; 5/7 PUNCTUM) | integration report §2 |
| Airyscan preset tuning | Cell1-3-Z and Cell2-2-Z only; 5 held out | integration report, scope |
| Pre-run ≥ 80 % | DV 2/19 (pixel-index seeds: C006, C013; the older convention also gave 2/19: C008, C014); Airyscan 2/7, both SACHET DRIFT; 3/7 lost at seed frame, all PUNCTUM | stage-1 report §5; review-track report §2; integration report §4 |
| Clean conversions | "None of the 7 would plausibly be accepted as a clean Rab5→Rab7 conversion by the card criteria" | integration report §4 |
| Unattended stage 5 | no event with R² ≥ 0.5 in both channels; 2/7 in Rab5 only | integration report §5 |
| Runtimes (script-internal) | S1 2.8–24.1 s per Airyscan cell, 28.9 s DV; S2 0.9–1.6 s; S3 1.0–2.5 s; S4 0.1–0.5 s; S5 0.7–1.7 s (Airyscan files with candidates); chain for 7 cells ≈ 5 min wall | integration report §4–§6, `runtimes_integration.csv` |
| Fiji start-up | ~5–6 s per call (wall − script time) | integration report §6 |
| SACHET settings | PSF_SIGMA / LINE_LENGTH minimum 1.25 / 13 (DV), 2.0 / 16 (Airyscan) | `presets.json`, FORMATS.md 3.7 |
| Schematic trace (Cell1-2-Z C001, unattended) | 23 frames, τ Rab5 133 s, R² 0.95; Rab7 R² ≈ 0 | `run_Cell1-2-Z/sachet/sachet_summary.csv` |

### Notes for the authors
- The Results paragraph reports a **scripted** review (every candidate accepted so the chain could run). Once the lead
  author has reviewed the cards, replace it with the human accept/reject counts and review times
  (`review/review_decisions.csv`, column `review_seconds`).
- "Identical to a Python prototype" refers to the stage-1 prototype (`Pipeline_realdata/DV`). Cite or describe it in the
  Supplement, or drop the clause.
- The Methods paragraph describes interactive stage 5 as the measurement. It has not been run on a display yet
  (USER_GUIDE §12).
- Supplementary Software: `dist/SACHET_Pipeline_v1.0.zip`. The licence is still a placeholder, and the contour plugin jar
  is binary-only.
