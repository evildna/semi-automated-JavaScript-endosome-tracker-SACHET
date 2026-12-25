# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versioning follows
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

Repository prepared for release alongside the accompanying manuscript. Not yet published.

### Added
- `scripts/SACHET_Endosome_Tracking.js`, the tracking script, restructured for release.
- Explicit parameter block written into ImageJ `Prefs`, making a run reproducible from
  the script alone (`APPLY_PARAMETERS`).
- Input validation for frame count, channel count and seed ROI.
- Documentation: `README.md`, `docs/KNOWN_ISSUES.md`, `docs/REFACTORING.md`,
  `docs/VALIDATION.md`, `plugin/README.md`.
- `CITATION.cff`, `LICENSE`, `.gitignore`.
- `original/`, holding the unmodified 2017-12-18 script for provenance.

### Changed
- The interactive correction routine now shares the tracking loop's measurement code
  instead of duplicating it.
- Named constants replace hard-coded values; variables renamed for clarity.
- Commented-out alternative code paths removed.

### Fixed
- Guarded a null-overlay dereference that threw when the plugin drew no contour.
- Ring-mean normalisation order in `measureIntensities()` (2026-10-04). The refactored script read
  `getAreaGrowShrink()` before `compute_sum_intensity()`. `getAreaGrowShrink()` is stateful and returns
  the pixel count of the last `compute_sum_intensity()` call, so the per-channel sums were divided by
  the pixel count of the amplitude image used inside `process()`, giving mean membrane intensities
  1.1–2.2× too high (frame-dependent); channel ratios and all positions were unaffected. The sum is now
  computed first and the area read immediately afterwards, per channel, as in `original/` and in
  `SACHET_Endosome_Tracking_pipeline.js`. The test stub `Measurement` in `test/harness.js` is now
  stateful as well, so `test/equivalence_test.js` fails on the old order (verified: 4 scenarios diverge
  with the previous script, all pass with the fix).

### Added (2026-12-25)
- `plugin/src/main/java/`, `plugin/pom.xml` and `plugin/src/main/resources/plugins.config`:
  the full Java source of the contour-fitting plugin, version 0.1.2-SNAPSHOT dated
  2018-10-20, recovered from its author Xiaochun Xu. The repository no longer depends on a
  binary-only component.
- `plugin/README.md` rewritten: build instructions, the provenance of the source, and the
  class-by-class comparison showing that this source reproduces both 2017 plugin builds —
  `PolarLines` compiles byte-identical to the 0.1.1 jar, three further classes are
  byte-identical to both 2017 jars, the remaining four differ only in compilation metadata,
  and setting `show_maxima_location = true` reproduces the 0.1.0 build used for the
  published measurements, instruction for instruction.
### Added (2026-12-25, example data)
- `examples/Rab5Rab7/`: a real two-colour recording of one maturing endosome (61 frames,
  10.03 s interval, 110 nm pixels, maximum-intensity projection; channel 1 Rab7, channel 2
  Rab5) with the seed coordinates
  x = 51, y = 49, an illustrated step-by-step guide, a movie of the whole recording, a time
  montage, a channel-intensity figure, the trace behind it and the script that regenerates them.
  `examples/Rab5Rab7/expected_output/Polygon Metric.csv`, a real Fiji run on that stack,
  61 rows with the full column set of the plugin build in `lib/`. The figures and the movie are
  drawn at the contour positions and radii of that run; the pictures themselves come from the
  raw stack. Checked against the stack: the contour sits on an object brighter than its
  surroundings in all 61 frames, the median radius stays between 3.8 and 6.4 px, and the
  centroid moves by at most 2.4 px per frame.

### Added (2026-12-25, media)
- `media/SACHET_overview.mp4`, a 38-second overview of the method: whole cell, one endosome,
  the tracking running in Fiji, and the curve fit (Rab5 τ = 62 ± 14 s, R² = 0.88). The desktop
  behind Fiji in the screen-recording section was blurred before publication; the Fiji windows
  and the results table are untouched.

### Added (2026-12-25, media)
- `media/SACHET_overview.gif`, a 380 px, 7 fps version of the overview movie, embedded at the
  top of the main README so that it plays on the front page and links to the full mp4.

### Known
- The parameter settings behind the reference run in `examples/Rab5Rab7/expected_output/`
  are not yet recorded.
- The plugin source still carries its `minimal-ij1-plugin` archetype identity
  (`com.mycompany`, "My Company", a non-existent `Main-Class`), and its `pom.xml` declares
  BSD while this repository is MIT. See `plugin/README.md`.
- No release has been tagged and nothing has been archived for a DOI.
- The refactor has not been executed against the plugin. See `docs/VALIDATION.md`.
- Inherited measurement-path issues are catalogued in `docs/KNOWN_ISSUES.md`.
