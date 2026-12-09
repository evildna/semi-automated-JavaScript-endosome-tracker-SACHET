/*
 * SACHET — Seeded Adaptive Contour & Hollow Endosome Tracking
 * Two-channel single-endosome tracking for ImageJ / Fiji.
 *
 * Language : JavaScript (Nashorn), run from Fiji's Script Editor.
 * Requires : the SACHET contour plugin on the ImageJ classpath
 *            (com.mycompany.lineinterpolate.PolarLines,
 *             com.mycompany.bayesian.MinimumErrorSolver).
 *
 * Input    : the front-most hyperstack, 2 channels, a time series.
 *            A single-point ROI must be placed on the endosome of interest
 *            in the frame where tracking should start.
 * Output   : the "Polygon Metric" ResultsTable (one row per tracked frame),
 *            an overlay of the fitted contours on the input stack, and an
 *            intensity-versus-frame plot.
 *
 * Licence  : see LICENSE at the repository root.
 */

importClass(Packages.ij.IJ);
importClass(Packages.ij.Prefs);
importClass(Packages.ij.ImagePlus);
importClass(Packages.ij.gui.PointRoi);
importClass(Packages.ij.gui.OvalRoi);
importClass(Packages.ij.gui.Overlay);
importClass(Packages.ij.gui.Plot);
importClass(Packages.ij.gui.NonBlockingGenericDialog);
importClass(Packages.ij.process.FloatProcessor);
importClass(Packages.java.util.Arrays);
importClass(Packages.com.mycompany.lineinterpolate.PolarLines);
importClass(Packages.com.mycompany.bayesian.MinimumErrorSolver);

// ---------------------------------------------------------------------------
// Acquisition / analysis parameters
//
// These are written into ImageJ Prefs and then re-read by the plugin, so a run
// is fully specified by this block. Set APPLY_PARAMETERS = false to fall back
// to whatever values were last entered in the plugin's own dialogs.
// ---------------------------------------------------------------------------
var APPLY_PARAMETERS   = true;

var NUM_ANGLES         = 20;    // radial line profiles per contour
var LINE_LENGTH        = 10;    // px; radial search length from the seed
var INTERPOLATION_WIDE = 20;    // px; line-profile integration width
var OVERSAMPLING       = 10;    // sub-pixel samples per pixel along a profile

var USE_DECONVOLUTION  = true;  // minimum-error (Bayesian) amplitude estimate
var PSF_SIGMA          = 1.5;   // px; Gaussian PSF sigma, match to the blob size

var CHANNEL_A          = 1;     // reported as "Red"   in table and plot
var CHANNEL_B          = 2;     // reported as "Green" in table and plot

var MIN_MEDIAN_RADIUS  = 2;     // px; contours smaller than this end the track
// var MIN_CIRCULARITY = 0.6;   // optional shape gate, disabled (see docs)

// ---------------------------------------------------------------------------
// Set-up
// ---------------------------------------------------------------------------
var DoubleArray = Java.type("double[]");

var imp = IJ.getImage();
if (imp.getNFrames() < 2) {
    IJ.error("SACHET", "A time series is required (this image has one frame).");
    throw "no time dimension";
}
if (imp.getNChannels() < 2) {
    IJ.error("SACHET", "Two channels are required.");
    throw "not a two-channel image";
}
if (imp.getRoi() === null || !(imp.getRoi() instanceof PointRoi)) {
    IJ.error("SACHET", "Place a single-point ROI on the endosome before running.");
    throw "no seed point";
}

var width      = imp.getWidth();
var height     = imp.getHeight();
var imgSize    = width * height;
var numFrames  = imp.getNFrames();

var startT     = imp.getT();      // tracking starts at the current frame
var zSlice     = imp.getZ();      // and stays on the current z position
var nFrames    = numFrames - startT + 1;

var frames       = new DoubleArray(nFrames);
var intensitiesA = new DoubleArray(nFrames);
var intensitiesB = new DoubleArray(nFrames);

var polars = new PolarLines();
if (APPLY_PARAMETERS) {
    Prefs.set("polar.line.num_angles",              NUM_ANGLES);
    Prefs.set("polar.line.length",                  LINE_LENGTH);
    Prefs.set("line.interpolation.width",           INTERPOLATION_WIDE);
    Prefs.set("line.interpolation.oversampling",    OVERSAMPLING);
    polars.loadPreference();
}

var solver = new MinimumErrorSolver();
solver.setGaussianKernel(PSF_SIGMA, false);

var overlay = new Overlay();

// scratch images: channel sum, and its deconvolved amplitude estimate
var ipMerge  = new FloatProcessor(width, height);
var impAmp   = new ImagePlus("amplitude_" + imp.getTitle(),
                             new FloatProcessor(width, height));

// ---------------------------------------------------------------------------
// Per-frame processing
// ---------------------------------------------------------------------------

/** Circular search region centred on the seed point, sized from LINE_LENGTH. */
function seedSearchRoi(point) {
    var poly   = point.getFloatPolygon();
    var radius = polars.line_length + 1;
    return new OvalRoi(poly.xpoints[0] - radius,
                       poly.ypoints[0] - radius,
                       2 * radius + 1, 2 * radius + 1);
}

/** Sum the two channels of frame f into ipMerge; return their processors. */
function mergeChannels(f) {
    imp.setT(f);
    imp.setC(CHANNEL_A);
    var ipA = imp.getProcessor().duplicate();
    imp.setC(CHANNEL_B);
    var ipB = imp.getProcessor();
    for (var p = 0; p < imgSize; p++) {
        ipMerge.setf(p, ipA.getf(p) + ipB.getf(p));
    }
    return { a: ipA, b: ipB };
}

/**
 * Fit a contour in frame f and append one row to the results table.
 * Returns true on success. On success the image ROI is moved to the fitted
 * centroid, which seeds the next frame.
 */
function fitContour(f) {
    var seed      = imp.getRoi();
    var searchRoi = seedSearchRoi(seed);

    var ip = mergeChannels(f);

    impAmp.setProcessor(USE_DECONVOLUTION
        ? solver.MinimumError_AMP(ipMerge, searchRoi)
        : ipMerge);
    impAmp.setRoi(seed);

    var ok    = polars.process(impAmp);
    var nrows = polars.table.getCounter();

    if (polars.measument === null) ok = false;
    if (ok) {
        var centroid = (polars.hull_measument !== null)
                     ? polars.hull_measument.getCentroid()
                     : polars.measument.getCentroid();
        imp.setRoi(new PointRoi(centroid.x, centroid.y));

        if (polars.measument.median_radius < MIN_MEDIAN_RADIUS) ok = false;

        polars.table.setValue(0, nrows - 1, "" + CHANNEL_A + "+" + CHANNEL_B);
        polars.table.setValue(1, nrows - 1, f);
        polars.table.setValue(2, nrows - 1, zSlice);
    }
    return { ok: ok, nrows: nrows, ipA: ip.a, ipB: ip.b };
}

/** Mean intensity inside the contour ring, for both channels, at index ft. */
function measureIntensities(ft, ipA, ipB) {
    var m = (polars.hull_measument !== null) ? polars.hull_measument
                                             : polars.measument;
    // getAreaGrowShrink() is stateful: it returns the pixel count of the LAST compute_sum_intensity() call.
    // The sum must therefore be computed first and the area read immediately afterwards, per channel
    // (order of the original 2017 script; fixed 2026-10-04, see CHANGELOG.md).
    var sumA = m.compute_sum_intensity(ipA);
    intensitiesA[ft] = sumA / m.getAreaGrowShrink();
    var sumB = m.compute_sum_intensity(ipB);
    intensitiesB[ft] = sumB / m.getAreaGrowShrink();

    polars.table.addValue("AVG Intensity-Red",   intensitiesA[ft]);
    polars.table.addValue("AVG Intensity-Green", intensitiesB[ft]);
    IJ.log("" + frames[ft] + "\t" + intensitiesA[ft] + "\t" + intensitiesB[ft]);
}

/** Copy the contours drawn by the plugin into the cumulative stack overlay. */
function collectOverlay(f) {
    var local = impAmp.getOverlay();
    if (local === null) return;
    var rois = local.duplicate().toArray();
    for (var i = 0; i < rois.length; i++) {
        rois[i].setPosition(CHANNEL_B, zSlice, f);
        overlay.add(rois[i]);
    }
}

/** Prompt for a new seed after a lost track. Returns false if the user cancels. */
function askForNewSeed(message) {
    imp.setOverlay(overlay);
    var gd = new NonBlockingGenericDialog("SACHET");
    gd.addMessage(message);
    gd.showDialog();
    return !gd.wasCanceled();
}

// ---------------------------------------------------------------------------
// Main tracking loop
// ---------------------------------------------------------------------------
IJ.log("frame no.\t Avg Intensity(Red)\t Avg Intensity(Green)");

var endT = startT;
for (var f = startT; f <= numFrames; f++) {
    var r = fitContour(f);
    endT = f;

    if (!r.ok) {
        if (!askForNewSeed("Lost the trajectory. Pick a point to continue, "
                         + "or press Cancel to stop tracking.")) break;
        if (r.nrows > 0) polars.table.deleteRow(r.nrows - 1);
        f = f - 1;                       // retry the same frame with the new seed
        continue;
    }

    var ft = f - startT;
    frames[ft] = f;
    measureIntensities(ft, r.ipA, r.ipB);
    collectOverlay(f);
    IJ.showProgress(f, numFrames);
}

polars.table.show("Polygon Metric");
IJ.showProgress(1.0);
imp.setOverlay(overlay);

// ---------------------------------------------------------------------------
// Interactive correction of individual frames
// ---------------------------------------------------------------------------

/** Drop every overlay ROI belonging to frame f0, so it can be redrawn. */
function clearOverlayForFrame(f0) {
    var rois = overlay.duplicate().toArray();
    overlay.clear();
    for (var i = 0; i < rois.length; i++) {
        if (rois[i].getTPosition() !== f0) overlay.add(rois[i]);
    }
}

/** Move the table's last row into position `row`, then drop the last row. */
function moveLastRowTo(row) {
    var nrows = polars.table.getCounter();
    var ncols = polars.table.getHeadings().length;
    for (var c = 0; c < ncols; c++) {
        polars.table.setValue(c, row, polars.table.getValueAsDouble(c, nrows - 1));
    }
    polars.table.deleteRow(nrows - 1);
}

/** Re-fit frame f0 from the seed the user has just placed. */
function correctFrame(f0) {
    clearOverlayForFrame(f0);

    while (true) {
        var r = fitContour(f0);
        if (r.ok) {
            var ft = f0 - startT;
            frames[ft] = f0;
            measureIntensities(ft, r.ipA, r.ipB);
            collectOverlay(f0);
            moveLastRowTo(ft);
            break;
        }
        // NOTE: as in the original script, cancelling here leaves the row that
        // the failed attempt may have appended. See docs/KNOWN_ISSUES.md.
        if (!askForNewSeed("Lost the trajectory. Pick a point to continue, "
                         + "or press Cancel to leave this frame unchanged.")) break;
    }

    polars.table.show("Polygon Metric");
    imp.setOverlay(overlay);
}

while (true) {
    var gd = new NonBlockingGenericDialog("SACHET");
    gd.addMessage("Correct the trajectory in the current frame?\n"
                + "\tPlace a point ROI and press OK to re-fit that frame;\n"
                + "\totherwise press Cancel to finish tracking.");
    gd.showDialog();
    if (gd.wasCanceled()) break;

    var f0 = imp.getT();
    if (f0 >= startT && f0 <= endT) correctFrame(f0);
    else IJ.showMessage("SACHET", "Frame " + f0 + " is outside the tracked range ("
                                + startT + "-" + endT + ").");
}

// ---------------------------------------------------------------------------
// Summary plot
// ---------------------------------------------------------------------------
if (endT > startT) {
    var n  = endT - startT + 1;
    var xs = Arrays.copyOf(frames, n);

    var plot = new Plot("SACHET intensity", "frame number", "mean intensity",
                        xs, Arrays.copyOf(intensitiesB, n));
    plot.setColor("red");
    plot.addPoints(xs, Arrays.copyOf(intensitiesA, n), Plot.LINE);
    plot.setColor("green");
    plot.addLegend("Green\nRed");
    plot.setLimitsToFit(true);
    plot.show();
}
