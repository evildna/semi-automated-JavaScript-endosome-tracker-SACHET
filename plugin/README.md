# Plugin source

The Java source of the contour-fitting plugin is **in this directory**, under
`src/main/java/`, together with its `pom.xml` and `plugins.config`. Earlier versions of
this repository carried only the compiled jar; the source was recovered from its author,
Xiaochun Xu, on 25 December 2026.

```
plugin/
  pom.xml                                  Maven project, version 0.1.2-SNAPSHOT
  src/main/resources/plugins.config        ImageJ menu entries
  src/main/java/com/mycompany/
    lineinterpolate/  PolarLines, LineInterpolate, PolygonMeasurement,
                      MeasurementSubPixel, PolarTransformation, line_interpolate
    bayesian/         MinimumErrorSolver, BayesianResults, GaussianKernelCreator,
                      BayesianSlover, BayesianSloverBlob, BayesianSloverCircle
    momentmetric/     Moment_Metric, MomentRegion, AreaIntensity, BoundRectangle,
                      CentroidCirle, PointCenroidMetric
    gui/              Demo_Plugins_Main_Frame
```

The tracking script uses only `lineinterpolate.PolarLines` and
`bayesian.MinimumErrorSolver`; `PolarLines` in turn uses `LineInterpolate`,
`PolygonMeasurement` and `MeasurementSubPixel`. The `momentmetric` and `gui` packages and
the other `bayesian` solvers are unused by SACHET and are kept only so that the project
builds as its author wrote it.

## Building

```bash
cd plugin
mvn package            # produces target/Demo_Plugins-0.1.2-SNAPSHOT.jar
```

Requires JDK 8 and Maven; the only dependency is `net.imagej:ij:1.50i`, declared in the
pom. The build has been verified here with `javac -source 8 -target 8` against that
ImageJ version: all 19 source files compile to 24 classes with no errors or warnings.

Copy the resulting jar into `Fiji.app/plugins/` and restart Fiji, as described in the
top-level README.

## Relationship between the source and the jar used for the paper

The source is version 0.1.2-SNAPSHOT, dated 2018-10-20. The jar in `lib/` is
0.1.0-SNAPSHOT, built 2017-12-18, and is the binary that produced the published
measurements. A third build, 0.1.1-SNAPSHOT of 2017-12-19, exists in the authors' records.
The three were compared class by class on 25 December 2026:

| Class | 0.1.2 source compiled, versus the 2017 jars |
|---|---|
| `PolarLines` | byte-identical to the 0.1.1 jar |
| `PolygonMeasurement`, `PolarTransformation`, `BayesianResults` | byte-identical to both the 0.1.0 and the 0.1.1 jar |
| `MinimumErrorSolver`, `LineInterpolate`, `MeasurementSubPixel`, `line_interpolate` | different file checksum, identical disassembled instruction streams; the difference is compilation metadata only |

The difference between the two 2017 builds is one field. `PolarLines.java` declares

```java
public final static boolean show_maxima_location = false;
```

which guards the three results-table columns `MAX Int@Contour`, `XC@MAX Int` and
`YC@MAX Int` (and their `-Hull` counterparts). Build 0.1.0 reports those columns, build
0.1.1 does not. Recompiling this source with the flag set to `true` reproduces the 0.1.0
jar instruction for instruction, the only differences being `ldc` → `ldc_w` where the
constant pool crosses 255 entries and the branch offsets that shift with it.

**One source tree therefore reproduces both builds, by one boolean.** The classes that
0.1.2 adds — `GaussianKernelCreator`, `AreaIntensity`, `BoundRectangle`, `CentroidCirle`,
`PointCenroidMetric` and one further GUI inner class — are later additions that lie
outside the SACHET code path.

## Provenance

From the jar manifests: `Built-By: xiaochun`, Apache Maven 3.0.5, JDK 1.8.0_91,
`Implementation-Date: 2017-12-18T17:08:30+0800` (0.1.0) and `2017-12-19T16:09:43+0800`
(0.1.1). The `pom.xml` names Xu Xiaochun as lead developer and Felix Margadant as
contributor.

The same source tree is also published by its author at
`https://github.com/weiwei-star/endosome`, single commit `9a17ee8`. That copy and the
copy sent directly by the author were compared file by file and are byte-identical, apart
from a `.gitignore` and two empty NetBeans build markers present only in the latter.

## Known rough edges, not yet changed

These are cosmetic but visible, and are deliberately left as received so that the source
matches the jar that produced the published numbers:

- the project still carries the `minimal-ij1-plugin` archetype coordinates: group id
  `com.mycompany`, organization "My Company", the archetype URL, and
  `Main-Class: com.mycompany.imagej.Process_Pixels`, a class that does not exist;
- the pom declares "Simplified BSD License" while this repository is released under MIT
  (see `../LICENSE`), a discrepancy the authors are resolving;
- every file begins with the NetBeans template comment "To change this license header…";
- several identifiers and output columns are misspelled (`Circirularity`,
  `search_first_local_maxmia`, `measument`, `float_ploygon`). The column names are part of
  the output format and are preserved so that existing analysis scripts keep working.

Renaming the package would break the `importClass` lines in the tracking script, so any
such cleanup has to change both in step and be revalidated against `demo/expected_output/`.

## What the four classes on the SACHET path do

- **`MinimumErrorSolver`** — for every pixel of a region of interest, fits a fixed-width
  Gaussian PSF plus a local background by minimum squared error and writes the fitted
  amplitude to the output image, so that a hollow ring stays a ring. The script calls
  `setGaussianKernel(PSF_SIGMA, false)` once, then `MinimumError_AMP(summed, roi)` per
  frame, with `roi` a circle of radius `LINE_LENGTH + 1` about the previous centroid.
- **`LineInterpolate`** — samples an image along a line at `OVERSAMPLING` samples per
  pixel, averaged across an `INTERPOLATION_WIDE` band perpendicular to it.
- **`PolarLines`** — casts `NUM_ANGLES` rays of length `LINE_LENGTH` from the seed, finds
  the rim on each profile (first local maximum, or the maximum nearest a given index),
  assembles the radii into a sub-pixel polygon and its convex hull, draws the rays as an
  overlay and fills the results table.
- **`PolygonMeasurement`** — the measured quantities: area, perimeter, circularity, the
  area centroid and the contour centroid (which are different numbers; the script uses the
  area centroid), mean and median radius, and the grown and shrunk polygons whose
  difference is the ring band in which each channel's intensity is summed.
