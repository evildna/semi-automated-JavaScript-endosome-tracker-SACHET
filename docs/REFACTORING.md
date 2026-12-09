# Refactoring record

The tracking script was reorganised for publication. The reference copy of the original
is `original/endosome_tracking_sum_channels_correct_efficient.js`; nothing in the
measurement path was altered.

## Structural changes

* **The correction routine no longer duplicates the main loop.** In the original,
  `correct_manually()` was a near-verbatim copy of the tracking loop body (about 70
  duplicated lines). Both now call the same `fitContour()`, `measureIntensities()` and
  `collectOverlay()` functions, so a change to the measurement path cannot diverge
  between the two.
* **Parameters are collected into one block at the top** and written into ImageJ `Prefs`
  before the plugin reads them. Previously `num_angles`, `line_length`,
  `interpolation width` and `oversampling` came from whatever the operator had last
  entered in the plugin's dialogs and were not recorded anywhere, so a run was not
  reproducible from the script alone. Set `APPLY_PARAMETERS = false` to restore the old
  behaviour.
* **Magic numbers are named**: the minimum median radius (`2`), the PSF sigma (`1.5`),
  the channel indices (`1`, `2`) and the `"1+2"` channel label are now constants.
* **Commented-out alternatives removed** — the disabled `BayesianSloverCircle` block, the
  `img_merge.show()` debugging calls, the unused `ip_bayesian` FloatProcessor, and the
  disabled circularity gate. The circularity gate is documented in
  `KNOWN_ISSUES.md` instead of being left in the source as dead code.
* **`for (var f = f0; f <= f0; f++)`** in the correction routine — a loop that runs once,
  used only so that `continue` could retry — is now an explicit `while` loop.
* **Variables renamed** to say what they hold: `img_bayesian` → `impAmp` (it holds the
  amplitude estimate, and holds the plain channel sum when deconvolution is off),
  `circl_roi` → `searchRoi`, `suc` → `ok`, `t` → `startT`.

## Behavioural changes

Three, all additive:

1. **Input validation.** The script now stops with a clear message if the image has one
   frame, fewer than two channels, or no point ROI. Previously these produced a
   `NullPointerException` or silent misbehaviour.
2. **Null-overlay guard.** `impAmp.getOverlay()` was dereferenced without a null check;
   if the plugin drew nothing, the script threw. It is now skipped.
3. **Parameters written to `Prefs`** (see above), opt-out via `APPLY_PARAMETERS`.

Nothing else changed: the same processors are passed to the same plugin calls in the
same order, the same contour-versus-hull preference is applied, the same rows are written
and deleted, and the plot is constructed with the same series and colour order — including
the original's ordering, in which the plot is created with the green series and the colour
is set afterwards.

## Verification status

The refactor has **not** been executed against the plugin — that requires Fiji and a test
image. Before relying on it, run both the original and the refactored script on the same
stack with the same seed point and confirm the *Polygon Metric* tables match.
`docs/VALIDATION.md` describes the check.
