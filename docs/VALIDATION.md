# Validating the refactored script

The refactor is intended to be measurement-identical to the original. Confirm this once,
on a representative stack, before using it for new analysis.

## Procedure

1. Open a two-channel time series with a clearly resolved endosome that is trackable for
   at least 20 frames without intervention.
2. **Run the original.** Open `original/endosome_tracking_sum_channels_correct_efficient.js`,
   place a point ROI on the endosome, run it, and press **Cancel** at the first correction
   prompt so no manual edits are made. Save the *Polygon Metric* table as
   `original.csv`. Note the parameter values shown in the plugin's dialogs.
3. **Clear** the results table and the image overlay.
4. **Run the refactored script** with `APPLY_PARAMETERS` set to the values noted in
   step 2, from the *same starting frame and the same seed pixel*. Save as
   `refactored.csv`.
5. **Compare.** The two tables should be identical to within floating-point noise:

```python
import pandas as pd
a = pd.read_csv("original.csv"); b = pd.read_csv("refactored.csv")
assert list(a.columns) == list(b.columns), "column mismatch"
assert len(a) == len(b), f"row count {len(a)} vs {len(b)}"
print((a.select_dtypes("number") - b.select_dtypes("number")).abs().max())
```

Every column maximum should be 0, or at the 1e-12 level.

## Expected discrepancies

* If the seed pixel differs by even one pixel the contours may differ slightly; repeat
  with the same seed before concluding the refactor changed something.
* If step 2's parameters were not recorded, the runs are not comparable — this is exactly
  the reproducibility gap the parameter block closes.
