#@ String (label="Stack path (empty = front-most image)", value="") stack_path
#@ Float (label="Seed x (px; -1 = point ROI on the image)", value=-1) seed_x
#@ Float (label="Seed y (px; -1 = point ROI on the image)", value=-1) seed_y
#@ Integer (label="Seed frame (0-based; -1 = current frame)", value=-1) seed_frame
#@ Integer (label="LINE_LENGTH (px)", value=13) line_length
#@ Float (label="PSF_SIGMA (px)", value=1.5) psf_sigma
#@ Integer (label="NUM_ANGLES", value=20) num_angles
#@ String (label="Output folder (empty = do not save)", value="") out_dir
#@ Boolean (label="Interactive (re-seed prompts + frame correction)", value=true) interactive
#@ Boolean (label="Unattended: auto re-seed at last centroid on loss", value=false) auto_reseed
#@ Integer (label="Unattended auto re-seed: max consecutive losses", value=10) max_consecutive_losses
#@ Integer (label="INTERPOLATION_WIDE (replay)", value=2) interp_wide
#@ String (label="Replay seeds CSV (frame,x,y; 1-based frames; empty = none)", value="") seeds_csv
#@ String (label="Event id (for params.txt)", value="") event_id
#@ Boolean (label="Close the image at the end (only if opened from a path)", value=true) close_when_done
/*
 * SACHET_replay_v1.1.js (12 Oct 2026) — copy of SACHET_Endosome_Tracking_pipeline_v1.1.js with two additions only:
 *   interp_wide (INTERPOLATION_WIDE as a parameter) and seeds_csv (frame,x,y: at these 1-based frames the seed is set to x,y
 *   before the fit; all other frames chain from the previous hull centroid exactly as in the pipeline). Used to replay the
 *   operator re-seeds of the published SACHET_benchmark runs at width 20 (as published) and 2 (v1.1).
 *
 * Base: SACHET_Endosome_Tracking_pipeline.js  —  version 1.0.0 (SACHET_Pipeline, 27 Sep 2026)
 * SACHET — Seeded Adaptive Contour & Hollow Endosome Tracking; two-channel single-endosome tracking for ImageJ / Fiji.
 *
 * Derived from the public script Code/sachet-github/scripts/SACHET_Endosome_Tracking.js. The contour algorithm
 * (PolarLines + MinimumErrorSolver, per-frame seed chain, MIN_MEDIAN_RADIUS gate, INTERPOLATION_WIDE 20,
 * OVERSAMPLING 10, USE_DECONVOLUTION true) is UNCHANGED. Changes versus the public script, and only these:
 *
 *  (1) BUG FIX — ring-mean normalisation order. The public script reads m.getAreaGrowShrink() BEFORE
 *      m.compute_sum_intensity(ip). getAreaGrowShrink() is stateful: it returns the pixel count of the LAST
 *      compute_sum_intensity() call, so the public script divides the raw-image sum by the count made on the
 *      amplitude image inside process() (zeros excluded) -> intensities ~x1.2 too high with frame-to-frame jitter.
 *      Here the sum is evaluated FIRST and the area read afterwards, per channel, as in the original lab script
 *      (original/endosome_tracking_sum_channels_correct_efficient.js) and in Benchmark_deformation/SACHET_batch.js.
 *  (2) PARAMETERS — stack path, seed x/y/frame, LINE_LENGTH, PSF_SIGMA, NUM_ANGLES, output folder, interactive
 *      true/false, auto re-seed on loss, event id are SciJava script parameters (#@). They can be given in the
 *      run dialog, on the command line (--run ... "key=value,..."), or by another script through ScriptService
 *      (SACHET_2_PreRun_SACHET.py / SACHET_5_Detailed_SACHET.py via sachet_run_lib.py). With stack_path empty and
 *      seed_x/seed_y = -1 the script behaves like the public one: front-most image, its point ROI, current frame.
 *      seed_frame is 0-based (pipeline convention); the ImageJ frame is seed_frame + 1.
 *  (3) OUTPUT — when out_dir is set the script writes to it: 'Polygon Metric.csv' (the plugin table, rows sorted by
 *      frame), Values.csv (frame_number, Green, Red — layout of SACHET_benchmark/Output_*), contours.csv (frame,
 *      roi_index, vertex, x, y: every ROI the plugin drew per frame; roi_index 1 = the contour polygon = table 'Area',
 *      2 = its convex hull, 4/5 = the grow/shrink ring band), RoiSet.zip (the same ROIs, name f<frame>_r<index>,
 *      loadable in the ROI Manager), params.txt (every parameter + result keys) and reseeds.csv.
 *      Frame numbers inside these SACHET-native files are 1-based ImageJ frames of the input stack (as in the public
 *      script); params.txt and reseeds.csv also give 0-based frames.
 *  (4) MODES — interactive=true keeps the original behaviour: 'Lost the trajectory' re-seed prompt and the final
 *      frame-correction loop, then the intensity plot. interactive=false (unattended): no dialogs; when the contour
 *      is lost the track ENDS (identical to SACHET_batch.js), or, with auto_reseed=true, the lost frame is skipped
 *      and the next frame re-seeded at the last good centroid (identical to size_sweep/SACHET_batch_reseed.js),
 *      ending after max_consecutive_losses consecutive losses. Headless sessions force interactive=false.
 *  (5) BOOK-KEEPING — a failed fit no longer leaves its partial row in the table (the public script's known issue in
 *      the correction loop: rows appended by a failed attempt are removed before retrying); rows are keyed by frame
 *      so a corrected frame replaces its row; every re-seed / correction is logged to reseeds.csv
 *      (frame, frame0, kind = manual_reseed | auto_skip | correction, seed_x, seed_y).
 *  (6) NonBlockingGenericDialog is loaded only in interactive mode (in a headless JVM its class fails to verify).
 *  (7) Tracking can start at any frame (seed_frame) and z stays at the current slice, as in the public script.
 *
 * Requires the SACHET contour plugin jar (Demo_Plugins-0.1.0-SNAPSHOT.jar: com.mycompany.lineinterpolate.PolarLines,
 * com.mycompany.bayesian.MinimumErrorSolver) in Fiji.app/plugins/ or on the class path.
 * Headless example (macOS):
 *   "/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64" --heap 6g -Djava.awt.headless=true \
 *     --class-path <lib>/Demo_Plugins-0.1.0-SNAPSHOT.jar --run SACHET_Endosome_Tracking_pipeline.js \
 *     "stack_path='/path/crop.tif',seed_x=22.1,seed_y=22.7,seed_frame=0,line_length=15,psf_sigma=1.5,num_angles=20,out_dir='/path/out',interactive=false"
 */

importClass(Packages.ij.IJ);
importClass(Packages.ij.Prefs);
importClass(Packages.ij.ImagePlus);
importClass(Packages.ij.gui.PointRoi);
importClass(Packages.ij.gui.OvalRoi);
importClass(Packages.ij.gui.Overlay);
importClass(Packages.ij.gui.Plot);
// NonBlockingGenericDialog is loaded lazily (Java.type) — importing it in a headless JVM raises a VerifyError
importClass(Packages.ij.process.FloatProcessor);
importClass(Packages.ij.measure.ResultsTable);
importClass(Packages.ij.io.RoiEncoder);
importClass(Packages.java.io.File);
importClass(Packages.java.io.PrintWriter);
importClass(Packages.java.io.FileOutputStream);
importClass(Packages.java.io.BufferedOutputStream);
importClass(Packages.java.io.DataOutputStream);
importClass(Packages.java.util.zip.ZipOutputStream);
importClass(Packages.java.util.zip.ZipEntry);
importClass(Packages.java.awt.GraphicsEnvironment);
importClass(Packages.com.mycompany.lineinterpolate.PolarLines);
importClass(Packages.com.mycompany.bayesian.MinimumErrorSolver);

var SCRIPT_VERSION = "SACHET_replay_v1.1.js (= SACHET_Endosome_Tracking_pipeline.js 1.1.0 + interp_wide/seeds_csv)";

// ---------------------------------------------------------------------------
// Acquisition / analysis parameters (as in the public script; three come from the script parameters)
// ---------------------------------------------------------------------------
var APPLY_PARAMETERS   = true;
var NUM_ANGLES         = num_angles;    // radial line profiles per contour (public default 20)
var LINE_LENGTH        = line_length;   // px; radial search length from the seed
var INTERPOLATION_WIDE = interp_wide;   // REPLAY copy (SACHET_benchmark/sachet_v1.1): width is a parameter so the operator seeds can be replayed at 2 (v1.1) and 20 (v1.0);
                                        // the plugin samples wide*OVERSAMPLING points at 1/OVERSAMPLING px, so 2 -> 2 px (was 20 -> 20 px, ~1 px inward bias)
var OVERSAMPLING       = 10;            // sub-pixel samples per pixel along a profile
var USE_DECONVOLUTION  = true;          // minimum-error (Bayesian) amplitude estimate
var PSF_SIGMA          = psf_sigma;     // px; Gaussian PSF sigma
var CHANNEL_A          = 1;             // reported as "Red"   (Rab5)
var CHANNEL_B          = 2;             // reported as "Green" (Rab7)
var MIN_MEDIAN_RADIUS  = 2;             // px; contours smaller than this end the track

var INTERACTIVE = (interactive == true) && !GraphicsEnvironment.isHeadless();
var AUTO_RESEED = (auto_reseed == true) && !INTERACTIVE;
if ((interactive == true) && !INTERACTIVE) IJ.log("SACHET: headless session -> interactive=false");
var SAVE = (out_dir !== null) && (("" + out_dir).length > 0);

// ---------------------------------------------------------------------------
// Set-up (change 2)
// ---------------------------------------------------------------------------
var DoubleArray = Java.type("double[]");
var openedHere = false;
var imp;
if (stack_path !== null && ("" + stack_path).length > 0) {
    imp = IJ.openImage(stack_path);
    if (imp === null) throw "SACHET: could not open " + stack_path;
    openedHere = true;
    if (imp.getNFrames() < 2 && imp.getNSlices() > 1) {       // a plain stack / Z-only hyperstack -> frames
        imp.setDimensions(imp.getNChannels(), 1, imp.getNSlices() * imp.getNFrames());
    }
    if (INTERACTIVE) imp.show();
} else {
    imp = IJ.getImage();
}
if (imp.getNFrames() < 2) { if (INTERACTIVE) IJ.error("SACHET", "A time series is required."); throw "no time dimension"; }
if (imp.getNChannels() < 2) { if (INTERACTIVE) IJ.error("SACHET", "Two channels are required."); throw "not a two-channel image"; }

if (seed_frame >= 0) imp.setPosition(CHANNEL_B, imp.getZ(), Math.min(seed_frame + 1, imp.getNFrames()));
if (seed_x >= 0 && seed_y >= 0) {
    imp.setRoi(new PointRoi(seed_x, seed_y));
}
if (imp.getRoi() === null || !(imp.getRoi() instanceof PointRoi)) {
    if (INTERACTIVE) IJ.error("SACHET", "Place a single-point ROI on the endosome before running (or give seed_x/seed_y).");
    throw "no seed point";
}
var seed0 = imp.getRoi().getFloatPolygon();
var SEED_X0 = seed0.xpoints[0], SEED_Y0 = seed0.ypoints[0];

var width      = imp.getWidth();
var height     = imp.getHeight();
var imgSize    = width * height;
var numFrames  = imp.getNFrames();
var startT     = imp.getT();      // tracking starts at the current frame (1-based)
var zSlice     = imp.getZ();      // and stays on the current z position

// per-frame results keyed by 1-based frame (change 5)
var intA = {}, intB = {};
var contourByFrame = {};          // f -> [ [roi_index, FloatPolygon, Roi], ... ]
var reseedLog = [];               // "frame,frame0,kind,x,y"

// REPLAY: per-frame seeds (operator clicks reconstructed from the published Polygon Metric X,Y columns)
var seedMap = {};
if (seeds_csv !== null && ("" + seeds_csv).length > 0) {
    var lines = ("" + IJ.openAsString(seeds_csv)).split("\n");
    for (var li = 1; li < lines.length; li++) {
        var q = lines[li].split(",");
        if (q.length >= 3 && q[0].length > 0) seedMap[parseInt(q[0])] = [parseFloat(q[1]), parseFloat(q[2])];
    }
}
var seedUsed = {};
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
var ipMerge = new FloatProcessor(width, height);
var impAmp  = new ImagePlus("amplitude_" + imp.getTitle(), new FloatProcessor(width, height));

// ---------------------------------------------------------------------------
// Per-frame processing (unchanged except where marked)
// ---------------------------------------------------------------------------
function seedSearchRoi(point) {
    var poly   = point.getFloatPolygon();
    var radius = polars.line_length + 1;
    return new OvalRoi(poly.xpoints[0] - radius, poly.ypoints[0] - radius, 2 * radius + 1, 2 * radius + 1);
}

function mergeChannels(f) {
    imp.setT(f);
    imp.setC(CHANNEL_A);
    var ipA = imp.getProcessor().duplicate();
    imp.setC(CHANNEL_B);
    var ipB = imp.getProcessor();
    for (var p = 0; p < imgSize; p++) ipMerge.setf(p, ipA.getf(p) + ipB.getf(p));
    return { a: ipA, b: ipB };
}

function fitContour(f) {
    var seed      = imp.getRoi();
    var searchRoi = seedSearchRoi(seed);
    var ip = mergeChannels(f);
    impAmp.setProcessor(USE_DECONVOLUTION ? solver.MinimumError_AMP(ipMerge, searchRoi) : ipMerge);
    impAmp.setRoi(seed);
    var ok    = polars.process(impAmp);
    var nrows = polars.table.getCounter();
    if (polars.measument === null) ok = false;
    if (ok) {
        var centroid = (polars.hull_measument !== null) ? polars.hull_measument.getCentroid()
                                                        : polars.measument.getCentroid();
        imp.setRoi(new PointRoi(centroid.x, centroid.y));
        if (polars.measument.median_radius < MIN_MEDIAN_RADIUS) ok = false;
        polars.table.setValue(0, nrows - 1, "" + CHANNEL_A + "+" + CHANNEL_B);
        polars.table.setValue(1, nrows - 1, f);
        polars.table.setValue(2, nrows - 1, zSlice);
    }
    return { ok: ok, nrows: nrows, ipA: ip.a, ipB: ip.b };
}

/** Change 1: sum FIRST, then the (stateful) ring area, separately for each channel. */
function measureIntensities(f, ipA, ipB) {
    var m = (polars.hull_measument !== null) ? polars.hull_measument : polars.measument;
    var sumA = m.compute_sum_intensity(ipA);
    intA[f] = sumA / m.getAreaGrowShrink();
    var sumB = m.compute_sum_intensity(ipB);
    intB[f] = sumB / m.getAreaGrowShrink();
    polars.table.addValue("AVG Intensity-Red",   intA[f]);
    polars.table.addValue("AVG Intensity-Green", intB[f]);
    IJ.log("" + f + "\t" + intA[f] + "\t" + intB[f]);
}

function collectOverlay(f) {
    var local = impAmp.getOverlay();
    contourByFrame[f] = [];
    if (local === null) return;
    var rois = local.duplicate().toArray();
    for (var i = 0; i < rois.length; i++) {
        rois[i].setPosition(CHANNEL_B, zSlice, f);
        overlay.add(rois[i]);
        contourByFrame[f].push([i, rois[i].getFloatPolygon(), rois[i]]);
    }
}

function dropRowsAfter(n) {        // change 5: remove rows appended by a failed attempt
    while (polars.table.getCounter() > n) polars.table.deleteRow(polars.table.getCounter() - 1);
}

function rowOfFrame(f) {
    var n = polars.table.getCounter();
    for (var r = 0; r < n; r++) if (polars.table.getValueAsDouble(1, r) == f) return r;
    return -1;
}

function currentSeedXY() {
    var p = imp.getRoi();
    if (p === null) return [NaN, NaN];
    var fp = p.getFloatPolygon();
    return [fp.xpoints[0], fp.ypoints[0]];
}

function logReseed(f, kind) {
    var s = currentSeedXY();
    reseedLog.push(f + "," + (f - 1) + "," + kind + "," + s[0] + "," + s[1]);
}

function askForNewSeed(message) {
    if (!INTERACTIVE) { IJ.log("SACHET: " + message + " (unattended run: stopping)"); return false; }
    imp.setOverlay(overlay);
    var gd = new (Java.type("ij.gui.NonBlockingGenericDialog"))("SACHET");
    gd.addMessage(message);
    gd.showDialog();
    return !gd.wasCanceled();
}

// ---------------------------------------------------------------------------
// Main tracking loop
// ---------------------------------------------------------------------------
IJ.log("frame no.\t Avg Intensity(Red)\t Avg Intensity(Green)");
var t_start = new Date().getTime();
var endT = startT - 1;
var lostAt = -1;                   // first lost frame (1-based) or -1
var nConsec = 0, lostFrames = [];
for (var f = startT; f <= numFrames; f++) {
    if (seedMap[f] !== undefined && seedUsed[f] === undefined) {      // REPLAY: operator re-seed at this frame
        seedUsed[f] = true;
        imp.setRoi(new PointRoi(seedMap[f][0], seedMap[f][1]));
        if (f != startT) logReseed(f, "replay_reseed");
    }
    var nBefore = polars.table.getCounter();
    var seedBefore = imp.getRoi();
    var r = fitContour(f);
    if (!r.ok) {
        dropRowsAfter(nBefore);
        if (lostAt < 0) lostAt = f;
        if (AUTO_RESEED) {
            nConsec++; lostFrames.push(f);
            imp.setRoi(seedBefore);
            logReseed(f, "auto_skip");
            IJ.log("SACHET: frame " + f + " lost, re-seeding at last good centroid (" + nConsec + " consecutive)");
            if (nConsec > max_consecutive_losses) break;
            continue;
        }
        if (!askForNewSeed("Lost the trajectory at frame " + f + ". Pick a point to continue, "
                         + "or press Cancel to stop tracking.")) break;
        logReseed(f, "manual_reseed");
        f = f - 1;                   // retry the same frame with the new seed
        continue;
    }
    nConsec = 0;
    endT = f;
    measureIntensities(f, r.ipA, r.ipB);
    collectOverlay(f);
    IJ.showProgress(f, numFrames);
}
IJ.showProgress(1.0);
if (INTERACTIVE) { polars.table.show("Polygon Metric"); imp.setOverlay(overlay); }

// ---------------------------------------------------------------------------
// Interactive correction of individual frames (interactive mode only)
// ---------------------------------------------------------------------------
function clearOverlayForFrame(f0) {
    var rois = overlay.duplicate().toArray();
    overlay.clear();
    for (var i = 0; i < rois.length; i++) if (rois[i].getTPosition() !== f0) overlay.add(rois[i]);
}

function moveLastRowTo(row) {
    var nrows = polars.table.getCounter();
    var ncols = polars.table.getLastColumn() + 1;
    for (var c = 0; c < ncols; c++) {
        if (!polars.table.columnExists(c)) continue;
        polars.table.setValue(c, row, polars.table.getValueAsDouble(c, nrows - 1));
    }
    polars.table.setValue(0, row, "" + CHANNEL_A + "+" + CHANNEL_B);
    polars.table.deleteRow(nrows - 1);
}

function correctFrame(f0) {
    while (true) {
        var nBefore = polars.table.getCounter();
        var r = fitContour(f0);
        if (r.ok) {
            logReseed(f0, "correction");
            clearOverlayForFrame(f0);
            measureIntensities(f0, r.ipA, r.ipB);
            collectOverlay(f0);
            var old = rowOfFrame(f0);
            if (old >= 0 && old < polars.table.getCounter() - 1) moveLastRowTo(old);
            if (f0 > endT) endT = f0;
            break;
        }
        dropRowsAfter(nBefore);
        if (!askForNewSeed("Lost the trajectory. Pick a point to continue, "
                         + "or press Cancel to leave this frame unchanged.")) break;
    }
    polars.table.show("Polygon Metric");
    imp.setOverlay(overlay);
}

if (INTERACTIVE) {
    while (true) {
        var gd = new (Java.type("ij.gui.NonBlockingGenericDialog"))("SACHET");
        gd.addMessage("Correct the trajectory in the current frame?\n"
                    + "\tPlace a point ROI and press OK to re-fit that frame;\n"
                    + "\totherwise press Cancel to finish tracking.");
        gd.showDialog();
        if (gd.wasCanceled()) break;
        var f0 = imp.getT();
        if (f0 >= startT && f0 <= numFrames) correctFrame(f0);
        else IJ.showMessage("SACHET", "Frame " + f0 + " is before the seed frame (" + startT + ").");
    }
}

// ---------------------------------------------------------------------------
// Results (change 3)
// ---------------------------------------------------------------------------
var trackedFrames = [];
for (var k in intA) trackedFrames.push(parseInt(k));
trackedFrames.sort(function (a, b) { return a - b; });
var nTracked = trackedFrames.length;
try { polars.table.sort("frame"); } catch (e) { IJ.log("SACHET: could not sort table: " + e); }
var runtime_s = (new Date().getTime() - t_start) / 1000.0;

if (SAVE) {
    var outFolder = new File(out_dir);
    if (!outFolder.exists()) outFolder.mkdirs();
    var sep = File.separator;
    polars.table.save(out_dir + sep + "Polygon Metric.csv");

    var vt = new ResultsTable();
    for (var i = 0; i < nTracked; i++) {
        var fr = trackedFrames[i];
        vt.incrementCounter();
        vt.addValue("frame_number", fr);
        vt.addValue("Green", intB[fr]);
        vt.addValue("Red",   intA[fr]);
    }
    vt.save(out_dir + sep + "Values.csv");

    var pw = new PrintWriter(out_dir + sep + "contours.csv");
    pw.println("frame,roi_index,vertex,x,y");
    var zos = new ZipOutputStream(new BufferedOutputStream(new FileOutputStream(out_dir + sep + "RoiSet.zip")));
    var dos = new DataOutputStream(zos);
    var re = new RoiEncoder(dos);
    for (var i = 0; i < nTracked; i++) {
        var fr = trackedFrames[i];
        var lst = contourByFrame[fr] || [];
        for (var j = 0; j < lst.length; j++) {
            var idx = lst[j][0], fp = lst[j][1], roi = lst[j][2];
            if (fp !== null && fp.npoints > 2) {
                for (var v = 0; v < fp.npoints; v++) pw.println(fr + "," + idx + "," + v + "," + fp.xpoints[v] + "," + fp.ypoints[v]);
            }
            var name = "f" + ("0000" + fr).slice(-4) + "_r" + idx;
            roi.setName(name);
            zos.putNextEntry(new ZipEntry(name + ".roi"));
            re.write(roi);
            dos.flush();
        }
    }
    pw.close();
    dos.close();

    var rw = new PrintWriter(out_dir + sep + "reseeds.csv");
    rw.println("frame,frame0,kind,seed_x,seed_y");
    for (var i = 0; i < reseedLog.length; i++) rw.println(reseedLog[i]);
    rw.close();

    var pp = new PrintWriter(out_dir + sep + "params.txt");
    pp.println("# " + SCRIPT_VERSION + " run, " + new Date().toString());
    pp.println("event_id = " + event_id);
    pp.println("stack = " + (openedHere ? stack_path : imp.getTitle()));
    pp.println("mode = " + (INTERACTIVE ? "interactive" : (AUTO_RESEED ? "unattended_auto_reseed" : "unattended")));
    pp.println("seed_x = " + SEED_X0);
    pp.println("seed_y = " + SEED_Y0);
    pp.println("seed_frame = " + startT + "   # 1-based ImageJ frame");
    pp.println("seed_frame0 = " + (startT - 1));
    pp.println("NUM_ANGLES = " + NUM_ANGLES);
    pp.println("LINE_LENGTH = " + LINE_LENGTH);
    pp.println("INTERPOLATION_WIDE = " + INTERPOLATION_WIDE);
    pp.println("seeds_csv = " + seeds_csv);
    pp.println("OVERSAMPLING = " + OVERSAMPLING);
    pp.println("PSF_SIGMA = " + PSF_SIGMA);
    pp.println("USE_DECONVOLUTION = " + USE_DECONVOLUTION);
    pp.println("MIN_MEDIAN_RADIUS = " + MIN_MEDIAN_RADIUS);
    pp.println("max_consecutive_losses = " + max_consecutive_losses);
    pp.println("normalisation_order = sum_then_area   # bug fix (1)");
    pp.println("n_frames_stack = " + numFrames);
    pp.println("frames_available = " + (numFrames - startT + 1));
    pp.println("frames_tracked = " + nTracked);
    pp.println("first_tracked_frame0 = " + (nTracked > 0 ? trackedFrames[0] - 1 : -1));
    pp.println("last_tracked_frame0 = " + (nTracked > 0 ? trackedFrames[nTracked - 1] - 1 : -1));
    pp.println("lost_at_frame0 = " + (lostAt > 0 ? lostAt - 1 : -1) + "   # first frame whose fit failed (-1 = never)");
    pp.println("reseeds = " + reseedLog.length);
    pp.println("auto_skipped_frames0 = " + lostFrames.map(function (x) { return x - 1; }).join(" "));
    pp.println("runtime_s = " + runtime_s);
    pp.println("imagej = " + IJ.getFullVersion());
    pp.close();
    IJ.log("SACHET done: " + nTracked + " frames tracked -> " + out_dir);
}

// ---------------------------------------------------------------------------
// Summary plot (interactive mode only)
// ---------------------------------------------------------------------------
if (INTERACTIVE && nTracked > 1) {
    var xs = new DoubleArray(nTracked), ya = new DoubleArray(nTracked), yb = new DoubleArray(nTracked);
    for (var i = 0; i < nTracked; i++) { xs[i] = trackedFrames[i]; ya[i] = intA[trackedFrames[i]]; yb[i] = intB[trackedFrames[i]]; }
    var plot = new Plot("SACHET intensity" + (event_id ? " " + event_id : ""), "frame number", "mean intensity");
    plot.setColor("green"); plot.addPoints(xs, yb, Plot.LINE);
    plot.setColor("red");   plot.addPoints(xs, ya, Plot.LINE);
    plot.addLegend("Green (Rab7)\nRed (Rab5)");
    plot.setLimitsToFit(true);
    plot.show();
}
if (openedHere && close_when_done) { imp.changes = false; imp.close(); }
