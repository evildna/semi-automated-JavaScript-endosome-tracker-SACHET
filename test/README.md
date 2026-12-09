# Tests

`equivalence_test.js` runs the original and the refactored tracking script side by side
against stubbed ImageJ and plugin classes, and asserts that they produce the same table
rows, the same frame sequence, the same per-channel intensities and the same overlay
count across four scenarios:

| | scenario |
|---|---|
| A | clean run, no corrections |
| B | a frame fails, the operator cancels and tracking stops early |
| C | a frame fails once, the operator re-seeds, the run completes |
| D | clean run followed by one manual frame correction |

Run it from the repository root with any standalone JavaScript engine:

```bash
# macOS, no installation needed
/System/Library/Frameworks/JavaScriptCore.framework/Versions/A/Helpers/jsc \
    test/equivalence_test.js

# or with a JDK that still ships Nashorn (8-14)
jjs test/equivalence_test.js
```

Expected output ends with `All scenarios equivalent.`

## What this does and does not cover

The stubs (`harness.js`) return fixed contour geometry, so this exercises the scripts'
**control flow and bookkeeping** — loop structure, retry-after-failure, row deletion,
row splicing during correction, overlay accumulation, plot construction. It cannot
verify the contour fitting, which lives in the compiled plugin.

For numerical validation against the real plugin, see `docs/VALIDATION.md`.

Scenario B intentionally passes with an orphan table row present in *both* scripts —
that is inherited behaviour documented in `docs/KNOWN_ISSUES.md`, not a regression.
