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

### Known
- The plugin is included only as a compiled jar; its source has not been located. See
  `plugin/README.md`.
- The refactor has not been executed against the plugin. See `docs/VALIDATION.md`.
- Inherited measurement-path issues are catalogued in `docs/KNOWN_ISSUES.md`.
