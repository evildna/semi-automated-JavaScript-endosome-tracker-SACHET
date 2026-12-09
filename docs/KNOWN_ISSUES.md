# Known issues

Behaviour inherited from the original script that was **deliberately preserved** rather
than silently changed. Each would alter published numbers if fixed, so the decision
belongs to the authors.

### 1. Row deletion after a failed fit may remove a good row

When a fit fails, the script deletes the last row of the results table before retrying:

```js
if (r.nrows > 0) polars.table.deleteRow(r.nrows - 1);
```

`r.nrows` is read *after* `PolarLines.process()` returns. If `process()` appended a
partial row before failing, this correctly removes it. If it failed without appending a
row, this deletes the **previous frame's valid measurement**, which is then not
recomputed.

Which of the two happens cannot be determined without the plugin source. A safe fix is
to record the row count *before* calling `process()` and delete only rows added during
the failed attempt.

### 2. Cancelling a correction can leave an orphan row

In the interactive correction loop, pressing **Cancel** after a failed re-fit breaks out
without deleting the row the failed attempt may have appended. The main tracking loop
behaves the same way on cancel. An orphan row is recognisable by a `frame` value that
duplicates an existing row, or by missing `AVG Intensity-*` values.

### 3. The last frame's `endT` is set even when the fit fails

`endT` advances before the success check, so if tracking stops on a failed frame the
plot's x-range includes one frame beyond the last valid measurement; the corresponding
intensity entries are zero rather than absent.

### 4. Tracking is confined to one z position

The z index is read once at the start and never updated. An endosome that drifts axially
out of the imaged plane will be lost. This is intentional for extended-focus projections,
where axial information has already been collapsed, but it makes the script unsuitable
for raw z-stacks.

### 5. Rows are keyed by frame, not by track identity

The table has no track ID column. Tracking a second endosome in the same image appends to
the same *Polygon Metric* table. Save and clear the table between endosomes.


## Resolved

- **Normalisation order of the ring mean (fixed 2026-10-04).** `measureIntensities()` in
  `scripts/SACHET_Endosome_Tracking.js` divided each channel's intensity sum by a stale pixel count
  returned by the stateful `getAreaGrowShrink()`. Fixed by computing the sum before reading the area,
  per channel. All results in the manuscript were obtained with the original script (`original/`),
  which has the correct order. See CHANGELOG.md.
