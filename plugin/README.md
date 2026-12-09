# Plugin source

The contour-fitting plugin is present in this repository **only as a compiled jar**
(`lib/Demo_Plugins-0.1.0-SNAPSHOT.jar`, built 2017-12-18). Its Java source has not been
located.

This must be resolved before release. Journals with a code-availability requirement will
not accept a binary-only dependency, and neither the plugin's build nor its algorithm can
be audited from the jar.

## What the jar contains

Built from the standard `pom-scijava` minimal ImageJ plugin archetype, never renamed —
group id `com.mycompany`, vendor "My Company", and the archetype's placeholder URL are
all still in place. It pins ImageJ `1.50i`. Classes:

| Class | Role |
|---|---|
| `lineinterpolate.PolarLines` | radial edge detection and contour assembly; the main entry point |
| `lineinterpolate.LineInterpolate` | sub-pixel sampling along a line |
| `lineinterpolate.PolygonMeasurement` | shape descriptors and ring intensity |
| `lineinterpolate.PolarTransformation` | polar resampling (not used by the tracking script) |
| `lineinterpolate.MeasurementSubPixel` | sub-pixel measurement helper |
| `bayesian.MinimumErrorSolver` | minimum-error amplitude estimate against a Gaussian PSF |
| `bayesian.BayesianSlover*` | earlier solver variants (not used) |
| `momentmetric.Moment_Metric` | image moments (not used) |
| `gui.Demo_Plugins_Main_Frame` | archetype demo window (not used) |

The tracking script uses only `PolarLines` and `MinimumErrorSolver`.

## Steps to take

1. **Recover the source** from Xiaochun Xu, who is recorded as the builder in the jar
   manifest (`Built-By: xiaochun`, Apache Maven 3.0.5, JDK 1.8.0_91).
2. Place it under `plugin/src/main/java/`, together with the `pom.xml` extracted from
   `META-INF/maven/com.mycompany/Demo_Plugins/pom.xml` in the jar.
3. **Rename the coordinates** away from the archetype placeholders before release:
   group id, artifact id, package name, vendor, URL and developer entries. Note that
   renaming the package breaks the `importClass` lines in the tracking script, which
   must be updated in step with it.
4. Update the `pom-scijava` parent and the ImageJ dependency to current versions, and
   drop `-SNAPSHOT` for a released version number.
5. Remove the unused archetype demo classes.

If the source cannot be recovered, the alternative is to reimplement the two classes the
script actually uses from their documented behaviour — a substantially larger task that
would also require revalidating every published measurement.
