#@ File (label="Input image (TIFF, DeltaVision, CZI, ... any Bio-Formats file)", style="file", required=false) input_file
#@ Boolean (label="Use the currently open image instead of the file", value=false) use_current_image
#@ File (label="Output (run) folder", style="directory") output_dir
#@ String (label="Microscope preset", choices={"deconvolved_widefield", "airyscan", "camera"}, value="deconvolved_widefield") preset_name
#@ File (label="presets.json (empty = Fiji.app/scripts/Plugins/SACHET/presets.json)", style="file", required=false) presets_file
#@ Integer (label="Rab5 channel (0-based)", value=0) rab5_channel
#@ Integer (label="Rab7 channel (0-based)", value=1) rab7_channel
#@ String (label="Projection", choices={"preset", "mip", "bestfocus3", "none"}, value="preset") projection_override
#@ String (label="Detector", choices={"LoG", "Cellpose"}, value="LoG") detector_name
#@ String (label="Detection mode ('spot' = puncta, 'ring' = hollow rings; 'preset' = preset value)", choices={"preset", "spot", "ring"}, value="preset") detection_mode_in
#@ File (label="Cellpose: python executable of the cellpose env (Cellpose only)", style="file", required=false) cellpose_python
#@ Float (label="Object radius (um; 0 = preset)", value=0) object_radius_um_in
#@ String (label="Quality threshold ('preset', 'otsu' or a number)", value="preset") quality_threshold_in
#@ Float (label="Linking max distance (x object radius; 0 = preset)", value=0) linking_x_radius_in
#@ Integer (label="Max frame gap for gap closing (-1 = preset)", value=-1) max_frame_gap_in
#@ Integer (label="Min track frames (0 = preset)", value=0) min_track_frames_in
#@ Float (label="Amplitude >= k x residual SD, k (0 = preset)", value=0) amp_sd_factor_in
#@ Float (label="Min R^2 of both fits (0 = preset)", value=0) min_r2_in
#@ Float (label="Min |delta red fraction| (0 = preset)", value=0) df_min_in
#@ Float (label="Frame interval in s (0 = from image metadata)", value=0) frame_interval_in
#@ Float (label="Raw pixel size in um (0 = from image metadata)", value=0) pixel_um_in
#@ Boolean (label="Write provisional pre-run crops for every candidate", value=true) write_prerun_crops
#@ Integer (label="Threads (0 = all cores)", value=0) n_threads_in
"""SACHET_1_Find_Candidates.py -- SACHET pipeline, script 1 of 5 (Fiji Jython; TrackMate 7).

Scans a whole two-colour (Rab5, Rab7) time-lapse, detects and tracks endosomes with TrackMate (LoG by default,
optionally TrackMate-Cellpose), reads out per-spot Rab5/Rab7 intensity with a local annulus background, fits arctan
models to every track with ImageJ's CurveFitter, applies the Rab5 -> Rab7 conversion rules of the stage-1 prototype
(candidate_rules.py, ported unchanged), flags the candidates, proposes crop boxes and seeds, and writes (see
docs/FORMATS.md):
    <out>/run_log.json, analysis_image.tif, detection_image.tif, tracks.csv, candidates.csv,
    candidates_map.png, candidates_map.tif, prerun_crops/<candidate_id>.tif, prerun_crops/seeds.csv

Menu: Plugins > SACHET > SACHET 1 Find Candidates.
Headless (macOS example; do NOT pass --headless to the jaunch launcher, the JVM property does the job):
  fiji-macos-arm64 --heap 8g -Djava.awt.headless=true --run SACHET_1_Find_Candidates.py \
     "input_file='/path/cell.tif',output_dir='/path/run',preset_name='deconvolved_widefield',presets_file='/path/presets.json'"
Unset parameters take the defaults above. Numeric overrides of 0 (or -1 / 'preset') mean "use the preset value".

Detection modes (preset key 'detection_mode', dialog override 'Detection mode'; FORMATS.md 3.4, 3.5, 3.11):
  spot  (default; camera, deconvolved_widefield) -- TrackMate LoG on the summed normalised channels, fixed disc read-out
        with the half-maximum radius. Unchanged from version 1.1.0.
  ring  (airyscan) -- resolved hollow rings. (a) The summed normalised channels are turned into a 'ring-filled' detection
        image in which rings become blobs (grey-scale closing with a disc of radius ring.fill_radius_um, optionally
        followed by a Gaussian; or a Gaussian of sigma = ring.gaussian_x_radius x object radius); TrackMate LoG then runs
        at object_radius_um on that image. (b) Ring-band read-out: per spot the ring radius is the median over
        ring.n_rays rays of the radial-profile peak (unfilled summed image, r in [ring.r_min_px, ring.r_max_um]); the
        centre is refined once to the mean of the per-ray peak points; the radius is median-smoothed along the track
        (+-ring.radius_smooth_frames); each channel is averaged over the band |d - R| <= ring.band_halfwidth_px and the
        background is the median of the 0.3-0.8 um annulus outside the band (other spots' bands excluded).
"""
import os, sys, math, json, csv, time, datetime

from java.lang import System, Runtime, Double
from java.util import Arrays
from java.util.concurrent import Executors, Callable
from java.awt import Color, Font, GraphicsEnvironment
from jarray import array as jarray, zeros as jzeros

from ij import IJ, ImagePlus, ImageStack, CompositeImage, WindowManager
from ij.process import FloatProcessor, ColorProcessor, ImageProcessor, Blitter
from ij.plugin import ZProjector, Binner
from ij.plugin.filter import GaussianBlur, RankFilters
from ij.gui import Roi, TextRoi, Overlay, Line
from ij.measure import CurveFitter

SCRIPT_NAME = "SACHET_1_Find_Candidates"
SCRIPT_VERSION = "1.2.0"
NUM_ANGLES_DEFAULT = 20
PARTIAL_COLOR = Color(255, 80, 0)


# =====================================================================================================================
# === BEGIN RULES ===  (port of Pipeline_realdata/DV/candidate_rules.py, md5 9ef224cea0099b7e48056ad69dc31705)
# Pure Jython + ij.measure.CurveFitter; no image access. test/verify_rules/verify_rules_fiji.py executes this block
# verbatim and compares its decisions with the Python prototype on identical traces.
#
# INPUT  rows: list of dicts for ONE track with keys frame (int), R, G (net intensities; NaN allowed) and optionally
#        eq_radius_px. OUTPUT dict with the RESULT_KEYS of candidate_rules.py.
# RULES (identical to candidate_rules.py):
#  1. n_valid (frames with finite R and G) >= MIN_LEN (8); long_track if >= PREF_LEN (10).
#  2. Rn = R / max(R), Gn = G / max(G) (reject if a max <= 0); red fraction f = Rn/(Rn+Gn) (frames with Rn+Gn <= 0 ignored).
#  3. arctan models y = A*(0.5 - s*atan((t-t0)/tau)/pi) + off, s = +1 (Rab5 on Rn, falling), s = -1 (Rab7 on Gn, rising);
#     least squares with A in [0,5], t0 in [t1 - W/2, t2 + W/2], tau in [0.3, 2W], off in [-2,2] (W = max(t2-t1, 1));
#     15 starts (t0 in linspace(t1,t2,5) x tau in (1, W/6, W/2)); lowest SSE kept.
#     CurveFitter custom formula, a = off, b = A, c = t0, d = tau; bounds by returning NaN outside the box.
#  4. candidate if ALL: amp_win >= AMP_SD_FACTOR x residual SD (both), R^2 >= MIN_R2 (both), drop_R > 0 and rise_G > 0,
#     (t0_R inside OR t0_G inside OR |df| >= DF_MIN) with df = mean f(last 3) - mean f(first 3) (needs >= 6 finite f).
#     partial = candidate AND not (both t0 inside).
#  5. score = min(drop_R, rise_G) x mean(R^2); dt0_frames = t0_G - t0_R.
#  6. ring_resolvable = median eq_radius_px >= RING_SIGMA_FACTOR x sigma_psf_px.
import math
from jarray import array as jarray
from ij.measure import CurveFitter
from java.util.concurrent import Executors, Callable
from java.lang import Throwable

MIN_LEN = 8
PREF_LEN = 10
AMP_SD_FACTOR = 3.0
MIN_R2 = 0.5
DF_MIN = 0.3
RING_SIGMA_FACTOR = 3.0
FIT_RESTARTS = 0          # CurveFitter restarts per start (the 15 starts provide the multi-start)
FIT_MAX_ITER = 4000
SNAP_A = 1e-6            # amplitudes below this are set to the bound A = 0
FIT_RETRIES = 3          # retries of one start after a Java exception inside CurveFitter (thread race, see fit_arctan)

RESULT_KEYS = ["n_valid", "long_track", "is_candidate", "partial", "reject_reason", "score", "t_first", "t_last",
               "A_R", "t0_R", "tau_R", "off_R", "r2_R", "sd_R", "amp_win_R", "A_G", "t0_G", "tau_G", "off_G", "r2_G",
               "sd_G", "amp_win_G", "drop_R", "rise_G", "f_first3", "f_last3", "df", "t0_R_inside", "t0_G_inside",
               "dt0_frames", "eq_radius_px", "ring_resolvable"]
NAN = float("nan")


def _isfinite(v):
    return v is not None and not (math.isnan(v) or math.isinf(v))


def _median(vals):
    v = sorted(vals)
    n = len(v)
    if n == 0:
        return NAN
    if n % 2:
        return v[n // 2]
    return 0.5 * (v[n // 2 - 1] + v[n // 2])


def _linspace(a, b, n):
    if n == 1:
        return [a]
    return [a + (b - a) * i / float(n - 1) for i in range(n)]


def _clip(v, lo, hi):
    return lo if v < lo else (hi if v > hi else v)


def arctan_model(t, A, t0, tau, off, s):
    return A * (0.5 - s * math.atan((t - t0) / tau) / math.pi) + off


def _formula(s, lo, hi):
    """CurveFitter macro formula, a = off, b = A, c = t0, d = tau; NaN outside the bounds (lo/hi in (A, t0, tau, off))."""
    sign = "-" if s > 0 else "+"
    return ("if (b<%r || b>%r || c<%r || c>%r || d<%r || d>%r || a<%r || a>%r) y = NaN; "
            "else y = a + b*(0.5 %s atan((x-c)/d)/PI);" %
            (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], lo[3], hi[3], sign))


def _cf_fit(t, y, formula, p0, s):
    """One CurveFitter run from p0 = (A, t0, tau, off). Returns ((A, t0, tau, off), sse) or None."""
    cf = CurveFitter(jarray(t, 'd'), jarray(y, 'd'))
    try:
        cf.setOffsetMultiplySlopeParams(-1, -1, -1)
    except Exception:
        pass
    cf.setMaxIterations(FIT_MAX_ITER)
    cf.setRestarts(FIT_RESTARTS)
    try:
        cf.getMinimizer().setRandomSeed(1)
    except Exception:
        pass
    cf.doCustomFit(formula, jarray([p0[3], p0[0], p0[1], p0[2]], 'd'), False)
    p = cf.getParams()
    if p is None or len(p) < 4:
        return None
    A, t0, tau, off = p[1], p[2], p[3], p[0]
    if not (_isfinite(A) and _isfinite(t0) and _isfinite(tau) and _isfinite(off)):
        return None
    # the simplex approaches a bound but never sits on it; snap A to its bound 0 (as scipy's bounded trf does) so a
    # flat fit has exactly zero change (-> 'direction' in the reject reasons, as in candidate_rules.py)
    if A < SNAP_A:
        A = 0.0
    sse = 0.0
    for ti, yi in zip(t, y):
        r = yi - arctan_model(ti, A, t0, tau, off, s)
        sse += r * r
    if not _isfinite(sse):
        return None
    return (A, t0, tau, off), sse


def fit_arctan(t, y, s):
    """Fit y = A*(0.5 - s*atan((t-t0)/tau)/pi) + off with A >= 0. Returns dict(A, t0, tau, off, r2, sd, amp_win, change)
    or None (same starts, bounds and outputs as candidate_rules.fit_arctan)."""
    t = [float(v) for v in t]
    y = [float(v) for v in y]
    t1, t2 = min(t), max(t)
    W = max(t2 - t1, 1.0)
    lo = [0.0, t1 - W / 2, 0.3, -2.0]
    hi = [5.0, t2 + W / 2, 2 * W, 2.0]
    formula = _formula(s, lo, hi)
    A0 = max(max(y) - min(y), 1e-3)
    best = None
    for t0g in _linspace(t1, t2, 5):
        for taug in (1.0, W / 6, W / 2):
            p0 = [min(A0, 4.9), t0g, float(_clip(taug, 0.31, 2 * W - 1e-3)), float(_clip(min(y), -1.9, 1.9))]
            r = None
            for _attempt in range(FIT_RETRIES):
                # CurveFitter's macro interpreter occasionally throws a Java NullPointerException ("this.pgm is null")
                # when many fits run in parallel; a Java exception is not caught by 'except Exception' in Jython, and
                # it aborted the whole run (seen 2/40 runs in the integration test). Retry the same start (deterministic).
                try:
                    r = _cf_fit(t, y, formula, p0, s)
                    break
                except (Exception, Throwable):
                    r = None
            if r is None:
                continue
            if best is None or r[1] < best[1]:
                best = r
    if best is None:
        return None
    (A, t0, tau, off), sse = best
    n = len(y)
    ym = sum(y) / n
    sst = sum((v - ym) ** 2 for v in y)
    r2 = 1.0 - sse / sst if sst > 0 else 0.0
    res = [yi - arctan_model(ti, A, t0, tau, off, s) for ti, yi in zip(t, y)]
    ddof = min(4, n - 1)
    rm = sum(res) / n
    sd = math.sqrt(sum((v - rm) ** 2 for v in res) / (n - ddof)) if n - ddof > 0 else NAN
    y1 = arctan_model(t1, A, t0, tau, off, s)
    y2 = arctan_model(t2, A, t0, tau, off, s)
    return dict(A=float(A), t0=float(t0), tau=float(tau), off=float(off), r2=float(r2), sd=float(sd),
                amp_win=float(abs(y1 - y2)), change=float(y2 - y1))


def conversion_score(rows, sigma_psf_px=None):
    """Apply the conversion-candidate rules to ONE track (list of dicts: frame, R, G[, eq_radius_px])."""
    out = dict((k, NAN) for k in RESULT_KEYS)
    out.update(is_candidate=False, partial=False, long_track=False, reject_reason="", ring_resolvable=False,
               t0_R_inside=False, t0_G_inside=False)
    d = sorted(rows, key=lambda r: r["frame"])
    d = [r for r in d if _isfinite(r["R"]) and _isfinite(r["G"])]
    n = len(d)
    out["n_valid"] = n
    if n and ("eq_radius_px" in d[0]):
        rv = [r["eq_radius_px"] for r in d if _isfinite(r.get("eq_radius_px"))]
        out["eq_radius_px"] = float(_median(rv)) if rv else NAN
        if sigma_psf_px is not None and _isfinite(out["eq_radius_px"]):
            out["ring_resolvable"] = bool(out["eq_radius_px"] >= RING_SIGMA_FACTOR * sigma_psf_px)
    if n < MIN_LEN:
        out["reject_reason"] = "short"
        return out
    out["long_track"] = n >= PREF_LEN
    t = [float(r["frame"]) for r in d]
    R = [float(r["R"]) for r in d]
    G = [float(r["G"]) for r in d]
    out["t_first"], out["t_last"] = min(t), max(t)
    if max(R) <= 0 or max(G) <= 0:
        out["reject_reason"] = "nonpositive_max"
        return out
    mR, mG = max(R), max(G)
    Rn = [v / mR for v in R]
    Gn = [v / mG for v in G]
    fv = []
    for a, b in zip(Rn, Gn):
        den = a + b
        if den > 0:
            fv.append(a / den)
    if len(fv) >= 6:
        out["f_first3"] = float(sum(fv[:3]) / 3.0)
        out["f_last3"] = float(sum(fv[-3:]) / 3.0)
        out["df"] = out["f_last3"] - out["f_first3"]
    fR = fit_arctan(t, Rn, +1)
    fG = fit_arctan(t, Gn, -1)
    if fR is None or fG is None:
        out["reject_reason"] = "fit_failed"
        return out
    for k in ("A", "t0", "tau", "off", "r2", "sd", "amp_win"):
        out[k + "_R"] = fR[k]
        out[k + "_G"] = fG[k]
    out["drop_R"] = -fR["change"]
    out["rise_G"] = fG["change"]
    out["t0_R_inside"] = bool(min(t) <= fR["t0"] <= max(t))
    out["t0_G_inside"] = bool(min(t) <= fG["t0"] <= max(t))
    out["dt0_frames"] = fG["t0"] - fR["t0"]
    out["score"] = float(min(out["drop_R"], out["rise_G"]) * 0.5 * (fR["r2"] + fG["r2"]))
    reasons = []
    if not (fR["amp_win"] >= AMP_SD_FACTOR * fR["sd"]): reasons.append("amp_R")
    if not (fG["amp_win"] >= AMP_SD_FACTOR * fG["sd"]): reasons.append("amp_G")
    if not (fR["r2"] >= MIN_R2): reasons.append("r2_R")
    if not (fG["r2"] >= MIN_R2): reasons.append("r2_G")
    if not (out["drop_R"] > 0 and out["rise_G"] > 0): reasons.append("direction")
    dfok = _isfinite(out["df"]) and abs(out["df"]) >= DF_MIN
    if not (out["t0_R_inside"] or out["t0_G_inside"] or dfok): reasons.append("no_midpoint_no_df")
    out["reject_reason"] = ";".join(reasons)
    out["is_candidate"] = len(reasons) == 0
    out["partial"] = bool(out["is_candidate"] and not (out["t0_R_inside"] and out["t0_G_inside"]))
    return out


class _Task(Callable):
    def __init__(self, fn, arg):
        self.fn = fn
        self.arg = arg

    def call(self):
        try:
            return ("ok", self.fn(self.arg))
        except (Exception, Throwable), e:
            return ("error", str(e))


def parallel_map(fn, args, n_threads):
    """map fn over args with a Java thread pool (Jython has no GIL). Exceptions are re-raised in the caller."""
    if n_threads <= 1 or len(args) < 2:
        return [fn(a) for a in args]
    pool = Executors.newFixedThreadPool(n_threads)
    try:
        futs = [pool.submit(_Task(fn, a)) for a in args]
        out = []
        for f in futs:
            st, v = f.get()
            if st != "ok":
                raise RuntimeError("worker failed: " + v)
            out.append(v)
        return out
    finally:
        pool.shutdown()
# === END RULES ===
# =====================================================================================================================


# ------------------------------------------------------------------------------------------------ small utilities
class PipelineError(Exception):
    pass


def log(msg):
    IJ.log("[SACHET 1] " + msg)
    IJ.showStatus("SACHET 1: " + msg[:80])


def fnum(v, nd=4):
    """CSV number formatting (FORMATS.md 3.1)."""
    if v is None:
        return ""
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, (int, long)):
        return str(v)
    try:
        v = float(v)
    except Exception:
        return str(v)
    if math.isnan(v) or math.isinf(v):
        return ""
    return ("%." + str(nd) + "f") % v if abs(v) < 1e6 else "%.6g" % v


def json_clean(o):
    if isinstance(o, dict):
        return dict((str(k), json_clean(v)) for k, v in o.items())
    if isinstance(o, (list, tuple)):
        return [json_clean(v) for v in o]
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return None
    if isinstance(o, (bool, int, long, float)) or o is None:
        return o
    if isinstance(o, basestring):
        return o
    return str(o)


def percentile_sorted(sa, p):
    """numpy-style linear-interpolation percentile of a sorted Java float[]."""
    n = len(sa)
    if n == 0:
        return NAN
    k = (n - 1) * p / 100.0
    f = int(math.floor(k))
    c = min(f + 1, n - 1)
    return sa[f] + (sa[c] - sa[f]) * (k - f)


def stack_percentiles(fps, plist):
    """Percentiles over all pixels of a list of FloatProcessors."""
    n = sum(fp.getWidth() * fp.getHeight() for fp in fps)
    buf = jzeros(n, 'f')
    pos = 0
    for fp in fps:
        px = fp.getPixels()
        System.arraycopy(px, 0, buf, pos, len(px))
        pos += len(px)
    Arrays.sort(buf)
    return [percentile_sorted(buf, p) for p in plist]


def headless():
    return GraphicsEnvironment.isHeadless()


# ------------------------------------------------------------------------------------------------ presets
def find_presets_file(p):
    cands = []
    if p is not None and str(p) not in ("", "None", "null"):
        cands.append(str(p))
    fiji = IJ.getDirectory("imagej")
    if fiji:
        cands += [os.path.join(fiji, "scripts", "Plugins", "SACHET", "presets.json"),
                  os.path.join(fiji, "scripts", "Plugins", "SACHET", "presets", "presets.json")]
    for c in cands:
        if os.path.isfile(c):
            return c
    raise PipelineError("presets.json not found (looked in: %s). Copy presets/presets.json to "
                        "Fiji.app/scripts/Plugins/SACHET/ or pick it in the dialog." % ", ".join(cands))


def load_preset(path, name):
    f = open(path, "r")
    try:
        allp = json.load(f)
    finally:
        f.close()
    if name not in allp:
        raise PipelineError("preset '%s' not in %s (available: %s)" % (name, path, ", ".join(k for k in allp if not k.startswith("_"))))
    return allp[name]


# ------------------------------------------------------------------------------------------------ image input
def open_input(path):
    imp = None
    low = path.lower()
    if low.endswith(".tif") or low.endswith(".tiff"):
        imp = IJ.openImage(path)
    if imp is None:
        try:
            from loci.plugins import BF
            imps = BF.openImagePlus(path)
            if imps is not None and len(imps) > 0:
                imp = imps[0]
        except Exception, e:
            log("Bio-Formats could not open the file: " + str(e))
    if imp is None:
        imp = IJ.openImage(path)
    if imp is None:
        raise PipelineError("could not open " + path)
    return imp


def pixel_size_um(imp):
    cal = imp.getCalibration()
    u = (cal.getUnit() or "").lower()
    pw = cal.pixelWidth
    if u in ("nm", "nanometer", "nanometers", "nanometre"):
        return pw / 1000.0
    if u in ("um", "micron", "microns", u"\u00b5m", "micrometer", "micrometre", "\xb5m"):
        return pw
    if u in ("mm",):
        return pw * 1000.0
    return None


def get_plane(imp, c, z, t):
    """float copy of one raw plane (c, z, t 0-based)."""
    ip = imp.getStack().getProcessor(imp.getStackIndex(c + 1, z + 1, t + 1))
    fp = ip.convertToFloatProcessor()
    if fp is ip:
        fp = ip.duplicate()
    return fp


def mip(planes):
    out = planes[0].duplicate()
    for p in planes[1:]:
        out.copyBits(p, 0, 0, Blitter.MAX)
    return out


def bestfocus3(planes_c0, planes_c1):
    """per-pixel local best-focus 3-slice max projection (FORMATS.md 3.4). Returns (fp_c0, fp_c1)."""
    Z = len(planes_c0)
    if Z < 2:
        return planes_c0[0].duplicate(), planes_c1[0].duplicate()
    w, h = planes_c0[0].getWidth(), planes_c0[0].getHeight()
    s0 = stack_percentiles(planes_c0, [99.5])[0] or 1.0
    s1 = stack_percentiles(planes_c1, [99.5])[0] or 1.0
    gb = GaussianBlur()
    foc = []
    for z in range(Z):
        a = planes_c0[z].duplicate(); a.multiply(1.0 / max(s0, 1e-9))
        b = planes_c1[z].duplicate(); b.multiply(1.0 / max(s1, 1e-9))
        a.copyBits(b, 0, 0, Blitter.ADD)
        a.convolve([0.0, 1.0, 0.0, 1.0, -4.0, 1.0, 0.0, 1.0, 0.0], 3, 3)
        a.sqr()
        gb.blurGaussian(a, 16.0, 16.0, 0.002)
        foc.append(a.getPixels())
    n = w * h
    zmap = FloatProcessor(w, h)
    zp = zmap.getPixels()
    for i in xrange(n):
        bz, bv = 0, foc[0][i]
        for z in range(1, Z):
            if foc[z][i] > bv:
                bz, bv = z, foc[z][i]
        zp[i] = bz
    RankFilters().rank(zmap, 15.0, RankFilters.MEDIAN)
    zp = zmap.getPixels()
    outs = []
    for planes in (planes_c0, planes_c1):
        o = FloatProcessor(w, h)
        op = o.getPixels()
        pp = [p.getPixels() for p in planes]
        for i in xrange(n):
            zb = int(round(zp[i]))
            z0, z1 = max(0, zb - 1), min(Z - 1, zb + 1)
            m = pp[z0][i]
            for z in range(z0 + 1, z1 + 1):
                if pp[z][i] > m:
                    m = pp[z][i]
            op[i] = m
        outs.append(o)
    return outs[0], outs[1]


def sum_bin(fp, b):
    if b <= 1:
        return fp
    out = Binner().shrink(ImagePlus("", fp), b, b, 1, Binner.SUM)
    return out.getProcessor().convertToFloatProcessor()


def preprocess(imp, chans, projection, gauss_sigma, b, raw_dims):
    """-> list over t of [fp_rab5, fp_rab7] on the analysis grid."""
    C, Z, T = raw_dims["channels"], raw_dims["slices"], raw_dims["frames"]
    gb = GaussianBlur()
    frames = []
    for t in range(T):
        per_c = []
        for c in chans:
            planes = []
            for z in range(Z):
                fp = get_plane(imp, c, z, t)
                if gauss_sigma > 0:
                    gb.blurGaussian(fp, gauss_sigma, gauss_sigma, 0.002)
                planes.append(fp)
            per_c.append(planes)
        if projection == "bestfocus3" and Z > 1:
            p0, p1 = bestfocus3(per_c[0], per_c[1])
        elif projection == "none" or Z == 1:
            if Z > 1:
                raise PipelineError("projection 'none' but the image has %d z slices" % Z)
            p0, p1 = per_c[0][0], per_c[1][0]
        else:
            p0, p1 = mip(per_c[0]), mip(per_c[1])
        frames.append([sum_bin(p0, b), sum_bin(p1, b)])
        if t % 5 == 0:
            IJ.showProgress(t + 1, T)
    return frames


def make_hyperstack(title, frames, px_um, dt, nc=2):
    w, h = frames[0][0].getWidth(), frames[0][0].getHeight()
    st = ImageStack(w, h)
    for t, fr in enumerate(frames):
        for c in range(nc):
            st.addSlice("c%d_t%d" % (c, t), fr[c])
    imp = ImagePlus(title, st)
    imp.setDimensions(nc, 1, len(frames))
    imp.setOpenAsHyperStack(True)
    cal = imp.getCalibration()
    cal.pixelWidth = px_um
    cal.pixelHeight = px_um
    cal.pixelDepth = 1.0
    cal.setUnit("micron")
    cal.frameInterval = dt
    cal.setTimeUnit("sec")
    imp.setCalibration(cal)
    if nc > 1:
        ci = CompositeImage(imp, CompositeImage.COMPOSITE)
        try:
            from ij.process import LUT
            ci.setChannelLut(LUT.createLutFromColor(Color.MAGENTA), 1)
            ci.setChannelLut(LUT.createLutFromColor(Color.GREEN), 2)
        except Exception:
            pass
        for c in range(nc):
            ci.setC(c + 1)
            ci.resetDisplayRange()
        ci.setC(1)
        return ci
    return imp


# ------------------------------------------------------------------------------------------------ TrackMate
def run_trackmate(det_imp, P, detector, cellpose_py, n_threads):
    from fiji.plugin.trackmate import Model, Settings, TrackMate, Logger
    from fiji.plugin.trackmate.tracking.jaqaman import SparseLAPTrackerFactory
    from fiji.plugin.trackmate.features import FeatureFilter
    from fiji.plugin.trackmate.util import TMUtils
    tmP = P["trackmate"]
    r_um = P["object_radius_um"]
    model = Model()
    model.setLogger(Logger.VOID_LOGGER)
    settings = Settings(det_imp)
    det_info = {}
    if detector == "Cellpose":
        try:
            from fiji.plugin.trackmate.cellpose import CellposeDetectorFactory
        except ImportError:
            raise PipelineError("Detector 'Cellpose' selected but TrackMate-Cellpose is not installed. In Fiji: Help > Update... > "
                                "Manage update sites > tick 'TrackMate-Cellpose', restart Fiji, and install cellpose in a "
                                "Python/conda env (pip install cellpose). Or run again with Detector = LoG.")
        if cellpose_py is None or not os.path.isfile(str(cellpose_py)):
            raise PipelineError("Detector 'Cellpose' needs the python executable of an environment with cellpose installed "
                                "(e.g. ~/miniconda3/envs/cellpose/bin/python); got: %s" % cellpose_py)
        fac = CellposeDetectorFactory()
        ds = fac.getDefaultSettings()
        cp = tmP.get("cellpose", {})

        def setk(keyname, default_key, value):
            k = getattr(CellposeDetectorFactory, keyname, default_key)
            if ds.containsKey(k):
                ds.put(k, value)
                det_info[k] = str(value)
        setk("KEY_CELLPOSE_PYTHON_FILEPATH", "CELLPOSE_PYTHON_FILEPATH", str(cellpose_py))
        setk("KEY_CELL_DIAMETER", "CELL_DIAMETER", float(cp.get("diameter_x_radius", 2.0) * r_um))
        setk("KEY_USE_GPU", "USE_GPU", bool(cp.get("use_gpu", False)))
        setk("KEY_SIMPLIFY_CONTOURS", "SIMPLIFY_CONTOURS", bool(cp.get("simplify_contours", True)))
        try:
            from fiji.plugin.trackmate.cellpose.CellposeSettings import PretrainedModel
            mname = str(cp.get("model", "cyto3")).upper()
            if hasattr(PretrainedModel, mname):
                setk("KEY_CELLPOSE_MODEL", "CELLPOSE_MODEL", getattr(PretrainedModel, mname))
            else:
                log("Cellpose model %s not offered by this TrackMate-Cellpose version; using its default" % mname)
        except Exception, e:
            log("could not set the Cellpose model (%s); using the default" % e)
        if ds.containsKey("TARGET_CHANNEL"):
            ds.put("TARGET_CHANNEL", 1)
        settings.detectorFactory = fac
        settings.detectorSettings = ds
    else:
        from fiji.plugin.trackmate.detection import LogDetectorFactory
        settings.detectorFactory = LogDetectorFactory()
        settings.detectorSettings = {"DO_SUBPIXEL_LOCALIZATION": bool(tmP.get("subpixel_localization", True)),
                                     "RADIUS": float(r_um), "TARGET_CHANNEL": 1, "THRESHOLD": 0.0,
                                     "DO_MEDIAN_FILTERING": bool(tmP.get("median_filter", False))}
        det_info = dict((str(k), v) for k, v in settings.detectorSettings.items())
    settings.trackerFactory = SparseLAPTrackerFactory()
    ts = settings.trackerFactory.getDefaultSettings()
    ts["LINKING_MAX_DISTANCE"] = float(tmP["linking_max_distance_x_radius"] * r_um)
    ts["ALLOW_GAP_CLOSING"] = bool(tmP.get("gap_closing", True))
    ts["GAP_CLOSING_MAX_DISTANCE"] = float(tmP.get("gap_closing_max_distance_x_radius", 2.0) * r_um)
    ts["MAX_FRAME_GAP"] = int(tmP.get("max_frame_gap", 2))
    ts["ALLOW_TRACK_SPLITTING"] = False
    ts["ALLOW_TRACK_MERGING"] = False
    settings.trackerSettings = ts
    settings.addAllAnalyzers()
    tm = TrackMate(model, settings)
    tm.setNumThreads(max(1, n_threads))
    t0 = time.time()
    if not tm.checkInput():
        raise PipelineError("TrackMate input check failed: " + str(tm.getErrorMessage()))
    if not tm.execDetection() or not tm.execInitialSpotFiltering() or not tm.computeSpotFeatures(True):
        raise PipelineError("TrackMate detection failed: " + str(tm.getErrorMessage()))
    q = [s.getFeature("QUALITY") for s in model.getSpots().iterable(False)]
    n_raw = len(q)
    qrule = tmP.get("quality_threshold", "otsu")
    if str(qrule).lower() == "otsu":
        thr = float(TMUtils.otsuThreshold(jarray(q, 'd'))) if n_raw > 2 else 0.0
    elif str(qrule).lower() == "otsu_log":
        # Otsu on log(quality): robust when a few very bright spots dominate the linear histogram (ring mode)
        lq = [math.log(v) for v in q if v > 0]
        thr = float(math.exp(TMUtils.otsuThreshold(jarray(lq, 'd')))) if len(lq) > 2 else 0.0
    else:
        thr = float(qrule)
    settings.addSpotFilter(FeatureFilter("QUALITY", thr, True))
    if not tm.execSpotFiltering(True):
        raise PipelineError("TrackMate spot filtering failed")
    t1 = time.time()
    if not tm.execTracking() or not tm.computeTrackFeatures(True) or not tm.execTrackFiltering(True):
        raise PipelineError("TrackMate tracking failed: " + str(tm.getErrorMessage()))
    t2 = time.time()
    tmod = model.getTrackModel()
    spots = []
    for tid in tmod.trackIDs(True):
        for s in tmod.trackSpots(tid):
            spots.append(dict(track_id=int(tid), spot_id=int(s.ID()), frame=int(round(s.getFeature("FRAME"))),
                              x_um=float(s.getFeature("POSITION_X")), y_um=float(s.getFeature("POSITION_Y")),
                              quality=float(s.getFeature("QUALITY")), radius_um=float(s.getFeature("RADIUS"))))
    info = dict(detector=detector, detector_settings=det_info,
                tracker_settings=dict((str(k), (v if isinstance(v, (int, long, float, bool)) else str(v))) for k, v in ts.items()),
                quality_threshold_rule=str(qrule), quality_threshold=thr, n_raw_spots=n_raw,
                n_spots_after_threshold=int(model.getSpots().getNSpots(True)), n_spots_in_tracks=len(spots),
                n_tracks=int(tmod.nTracks(True)))
    return spots, info, (t1 - t0), (t2 - t1)


# ------------------------------------------------------------------------------------------------ read-out
def make_readout_fn(frames_px, det_px, W, H, spots_by_frame, px_um, P):
    ro = P["readout"]
    a_in = ro["annulus_in_um"] / px_um
    a_out = ro["annulus_out_um"] / px_um
    hmw = float(ro.get("halfmax_window_px", 8))
    det_is_cellpose = P["_detector"] == "Cellpose"

    def disc_bounds(cx, cy, r):
        return (max(0, int(math.floor(cx - r))), min(W - 1, int(math.ceil(cx + r))),
                max(0, int(math.floor(cy - r))), min(H - 1, int(math.ceil(cy + r))))

    def readout_frame(t):
        sp = spots_by_frame.get(t, [])
        Rp, Gp = frames_px[t]
        Sp = det_px[t]
        occ = jzeros(W * H, 'b')
        for s in sp:
            cx, cy, r = s["x"], s["y"], s["r_meas"]
            x0, x1, y0, y1 = disc_bounds(cx, cy, r)
            r2 = r * r
            for yy in xrange(y0, y1 + 1):
                dy2 = (yy - cy) ** 2
                row = yy * W
                for xx in xrange(x0, x1 + 1):
                    if (xx - cx) ** 2 + dy2 <= r2:
                        occ[row + xx] = 1
        # spatial hash for Voronoi restriction
        cell = max(4.0, hmw)
        grid = {}
        for s in sp:
            key = (int(s["x"] // cell), int(s["y"] // cell))
            grid.setdefault(key, []).append(s)
        out = []
        for s in sp:
            cx, cy, r = s["x"], s["y"], s["r_meas"]
            # measurement disc
            x0, x1, y0, y1 = disc_bounds(cx, cy, r)
            r2 = r * r
            sr = sg = 0.0
            nin = 0
            core = []
            for yy in xrange(y0, y1 + 1):
                dy2 = (yy - cy) ** 2
                row = yy * W
                for xx in xrange(x0, x1 + 1):
                    if (xx - cx) ** 2 + dy2 <= r2:
                        k = row + xx
                        sr += Rp[k]; sg += Gp[k]; nin += 1
                        core.append(k)
            if nin == 0:
                continue
            Rm, Gm = sr / nin, sg / nin
            # annulus: a_in < d <= a_out, d = exact Euclidean distance (pixel centres) to the nearest pixel of the
            # measurement disc (= scipy distance_transform_edt of the prototype); other spots' discs excluded.
            # The nearest disc pixel of an outside pixel is always a disc-boundary pixel, so only those are tested.
            cset = set(core)
            bnd = []
            for k in core:
                ky, kx = k // W, k % W
                if ((kx - 1 < 0 or (k - 1) not in cset) or (kx + 1 >= W or (k + 1) not in cset) or
                        (ky - 1 < 0 or (k - W) not in cset) or (ky + 1 >= H or (k + W) not in cset)):
                    bnd.append((kx, ky))
            ro_ = r + a_out + 1.0
            ai2, ao2 = a_in * a_in, a_out * a_out
            lo_ = max(0.0, r + a_in - 1.5) ** 2
            x0, x1, y0, y1 = disc_bounds(cx, cy, ro_)
            ar, ag, asd = [], [], []
            for yy in xrange(y0, y1 + 1):
                dy2 = (yy - cy) ** 2
                row = yy * W
                for xx in xrange(x0, x1 + 1):
                    k = row + xx
                    if occ[k] != 0:
                        continue
                    if (xx - cx) ** 2 + dy2 < lo_:
                        continue
                    dm = 1e30
                    for (bx, by) in bnd:
                        dd = (xx - bx) * (xx - bx) + (yy - by) * (yy - by)
                        if dd < dm:
                            dm = dd
                    if ai2 < dm <= ao2:
                        ar.append(Rp[k]); ag.append(Gp[k]); asd.append(Sp[k])
            if len(ar) >= 5:
                Rb, Gb, Sb = _median(ar), _median(ag), _median(asd)
            else:
                Rb = Gb = NAN
                pw = []
                for yy in xrange(y0, y1 + 1):
                    for xx in xrange(x0, x1 + 1):
                        pw.append(Sp[yy * W + xx])
                pw.sort()
                Sb = pw[int(0.2 * (len(pw) - 1))] if pw else 0.0
            # radius
            if det_is_cellpose:
                rad = s["radius_um"] / px_um
            else:
                rad = halfmax_radius(Sp, W, H, cx, cy, core, Sb, hmw, grid, cell, s)
            out.append(dict(track_id=s["track_id"], frame=t, x=cx, y=cy, radius_px=rad, quality=s["quality"],
                            R_mean=Rm, G_mean=Gm, R_bg=Rb, G_bg=Gb, R_net=Rm - Rb, G_net=Gm - Gb, n_annulus=len(ar)))
        return out

    return readout_frame


def halfmax_radius(Sp, W, H, cx, cy, core, sbg, hmw, grid, cell, me):
    """equivalent radius of the half-maximum region of the detection image around the spot (FORMATS.md 3.5)."""
    gx, gy = int(cx // cell), int(cy // cell)
    reach = int(math.ceil(2 * hmw / cell)) + 1
    others = []
    for ix in range(gx - reach, gx + reach + 1):
        for iy in range(gy - reach, gy + reach + 1):
            for o in grid.get((ix, iy), ()):
                if o is not me:
                    if (o["x"] - cx) ** 2 + (o["y"] - cy) ** 2 <= (2 * hmw + 1) ** 2:
                        others.append((o["x"], o["y"]))
    x0, x1 = max(0, int(math.floor(cx - hmw))), min(W - 1, int(math.ceil(cx + hmw)))
    y0, y1 = max(0, int(math.floor(cy - hmw))), min(H - 1, int(math.ceil(cy + hmw)))
    bw, bh = x1 - x0 + 1, y1 - y0 + 1
    win = [False] * (bw * bh)
    h2 = hmw * hmw
    for j in xrange(bh):
        yy = y0 + j
        dy2 = (yy - cy) ** 2
        for i in xrange(bw):
            xx = x0 + i
            d2 = (xx - cx) ** 2 + dy2
            if d2 > h2:
                continue
            ok = True
            for (ox, oy) in others:
                if (xx - ox) ** 2 + (yy - oy) ** 2 < d2:
                    ok = False
                    break
            if ok:
                win[j * bw + i] = True
    # core = disc & window (fallback: disc)
    corew = []
    for k in core:
        yy, xx = k // W, k % W
        if x0 <= xx <= x1 and y0 <= yy <= y1 and win[(yy - y0) * bw + (xx - x0)]:
            corew.append(k)
    if not corew:
        corew = core
    pk_k = corew[0]
    for k in corew:
        if Sp[k] > Sp[pk_k]:
            pk_k = k
    pk = Sp[pk_k]
    thr = 0.5 * (pk + sbg)
    py, pxx = pk_k // W - y0, pk_k % W - x0
    if not (0 <= py < bh and 0 <= pxx < bw):
        return 0.0
    st0 = py * bw + pxx
    if not (win[st0] and Sp[pk_k] >= thr):
        return 0.0
    comp = [False] * (bw * bh)
    comp[st0] = True
    stack = [st0]
    while stack:
        k = stack.pop()
        j, i = k // bw, k % bw
        for (jj, ii) in ((j - 1, i), (j + 1, i), (j, i - 1), (j, i + 1)):
            if 0 <= jj < bh and 0 <= ii < bw:
                kk = jj * bw + ii
                if not comp[kk] and win[kk] and Sp[(y0 + jj) * W + x0 + ii] >= thr:
                    comp[kk] = True
                    stack.append(kk)
    # fill holes: complement pixels reachable from the box border are outside
    outside = [False] * (bw * bh)
    stack = []
    for j in xrange(bh):
        for i in (0, bw - 1):
            k = j * bw + i
            if not comp[k] and not outside[k]:
                outside[k] = True; stack.append(k)
    for i in xrange(bw):
        for j in (0, bh - 1):
            k = j * bw + i
            if not comp[k] and not outside[k]:
                outside[k] = True; stack.append(k)
    while stack:
        k = stack.pop()
        j, i = k // bw, k % bw
        for (jj, ii) in ((j - 1, i), (j + 1, i), (j, i - 1), (j, i + 1)):
            if 0 <= jj < bh and 0 <= ii < bw:
                kk = jj * bw + ii
                if not comp[kk] and not outside[kk]:
                    outside[kk] = True
                    stack.append(kk)
    area = bw * bh - sum(1 for v in outside if v)
    return math.sqrt(area / math.pi)


# ------------------------------------------------------------------------------------------------ ring mode
RING_DEFAULTS = {"fill_method": "annulus", "fill_radius_um": 0.5, "gaussian_x_radius": 0.5, "post_sigma_um": 0.0,
                 "annulus_radii_um": [0.38, 0.51, 0.64], "annulus_width_px": 1.5, "annulus_pad_px": 3.0,
                 "n_rays": 20, "r_min_px": 1.0, "r_max_um": 1.1, "r_step_px": 0.5, "band_halfwidth_px": 2.0,
                 "radius_smooth_frames": 2, "refine_centre": True, "max_centre_shift_x_radius": 0.5,
                 "ring_sigma_factor": 2.0}


def ring_params(P):
    rg = dict(RING_DEFAULTS)
    for k, v in (P.get("ring", {}) or {}).items():
        if not str(k).startswith("_"):
            rg[str(k)] = v
    return rg


def annulus_kernel(R0, w, pad):
    """zero-mean ring template: Gaussian wall of radius R0 (px) and sd w (px) minus its mean over the disc d <= R0 + pad,
    normalised to unit absolute sum. Correlation with it is maximal at the centre of a ring of radius R0 (a Hough-like
    ring-centre map); flat regions give 0."""
    n = int(math.ceil(R0 + pad))
    size = 2 * n + 1
    k = [0.0] * (size * size)
    inside = []
    for j in range(size):
        for i in range(size):
            r = math.hypot(i - n, j - n)
            if r <= R0 + pad:
                k[j * size + i] = math.exp(-0.5 * ((r - R0) / w) ** 2)
                inside.append(j * size + i)
    m = sum(k[q] for q in inside) / len(inside)
    for q in inside:
        k[q] -= m
    a = sum(abs(v) for v in k)
    return jarray([v / a for v in k], 'f'), size


def grey_fill_holes(fp):
    """grey-scale hole filling (morphological reconstruction by erosion from the image border; Vincent 1993,
    sequential raster algorithm, 4-connectivity): every regional minimum not connected to the border is raised to
    the lowest level at which it spills out -> the lumen of a closed ring is filled to its wall minimum."""
    W, H = fp.getWidth(), fp.getHeight()
    mask = fp.getPixels()
    big = max(mask) if len(mask) else 0.0
    m = jzeros(W * H, 'f')
    for i in xrange(W * H):
        m[i] = big
    for x in xrange(W):
        m[x] = mask[x]; m[(H - 1) * W + x] = mask[(H - 1) * W + x]
    for y in xrange(H):
        m[y * W] = mask[y * W]; m[y * W + W - 1] = mask[y * W + W - 1]
    changed = True
    it = 0
    while changed and it < 500:
        changed = False
        it += 1
        for y in xrange(H):
            row = y * W
            for x in xrange(W):
                k = row + x
                v = m[k]
                if x > 0 and m[k - 1] < v: v = m[k - 1]
                if y > 0 and m[k - W] < v: v = m[k - W]
                if v < mask[k]: v = mask[k]
                if v < m[k]:
                    m[k] = v; changed = True
        for y in xrange(H - 1, -1, -1):
            row = y * W
            for x in xrange(W - 1, -1, -1):
                k = row + x
                v = m[k]
                if x < W - 1 and m[k + 1] < v: v = m[k + 1]
                if y < H - 1 and m[k + W] < v: v = m[k + W]
                if v < mask[k]: v = mask[k]
                if v < m[k]:
                    m[k] = v; changed = True
    return FloatProcessor(W, H, m)


def ring_fill_frames(sum_frames, rg, px_um, obj_r_px):
    """ring mode (a): turn hollow rings of the summed normalised image into blobs for TrackMate LoG.
    fill_method 'annulus'   = max over annulus_radii_um of the correlation with a zero-mean ring template (annulus_kernel),
                              clipped at 0: a blob at every ring centre (default for airyscan);
                'closing'   = grey-scale closing (RankFilters MAX then MIN) with a disc of radius fill_radius_um;
                'fillholes' = grey-scale hole filling (grey_fill_holes);
                'gaussian'  = Gaussian of sigma = gaussian_x_radius x object radius (px);
                'none'      = no filling (LoG on the summed image, as in spot mode);
    post_sigma_um > 0 adds a Gaussian afterwards."""
    from ij.plugin.filter import Convolver
    method = str(rg.get("fill_method", "annulus")).lower()
    rc = float(rg.get("fill_radius_um", 0.5)) / px_um
    gsig = float(rg.get("gaussian_x_radius", 0.5)) * obj_r_px
    psig = float(rg.get("post_sigma_um", 0.0)) / px_um
    radii = [float(r) / px_um for r in rg.get("annulus_radii_um", [0.5])]
    kernels = [annulus_kernel(r, float(rg.get("annulus_width_px", 1.5)), float(rg.get("annulus_pad_px", 3.0))) for r in radii]
    rf = RankFilters()
    gb = GaussianBlur()
    out = []
    for s in sum_frames:
        if method == "annulus":
            a = None
            for (kern, ks) in kernels:
                b = s.duplicate()
                cv = Convolver()
                cv.setNormalize(False)
                cv.convolve(b, kern, ks, ks)
                if a is None:
                    a = b
                else:
                    a.copyBits(b, 0, 0, Blitter.MAX)
            a.min(0.0)
        elif method == "closing":
            a = s.duplicate()
            rf.rank(a, rc, RankFilters.MAX)
            rf.rank(a, rc, RankFilters.MIN)
        elif method == "fillholes":
            a = grey_fill_holes(s)
        elif method == "gaussian":
            a = s.duplicate()
            gb.blurGaussian(a, gsig, gsig, 0.002)
        elif method == "none":
            a = s.duplicate()
        else:
            raise PipelineError("ring.fill_method must be 'annulus', 'closing', 'fillholes', 'gaussian' or 'none', got '%s'" % method)
        if psig > 0:
            gb.blurGaussian(a, psig, psig, 0.002)
        out.append(a)
    info = dict(method=method)
    if method == "annulus":
        info.update(annulus_radii_px=radii, annulus_width_px=float(rg.get("annulus_width_px", 1.5)),
                    annulus_pad_px=float(rg.get("annulus_pad_px", 3.0)))
    elif method == "closing":
        info["closing_radius_px"] = rc
    elif method == "gaussian":
        info["gaussian_sigma_px"] = gsig
    if psig > 0:
        info["post_sigma_px"] = psig
    return out, info


def _bilin(px, W, H, x, y):
    if x < 0 or y < 0 or x > W - 1 or y > H - 1:
        return NAN
    x0 = int(x); y0 = int(y)
    x1 = x0 + 1 if x0 + 1 < W else x0
    y1 = y0 + 1 if y0 + 1 < H else y0
    fx = x - x0; fy = y - y0
    r0 = y0 * W; r1 = y1 * W
    return ((px[r0 + x0] * (1 - fx) + px[r0 + x1] * fx) * (1 - fy) +
            (px[r1 + x0] * (1 - fx) + px[r1 + x1] * fx) * fy)


def ray_peaks(px, W, H, cx, cy, rays, rmin, rmax, step):
    """radial-profile peak along each ray (as SACHET's radial search): list of (r_peak, ux, uy)."""
    out = []
    nst = int(math.floor((rmax - rmin) / step + 1e-9)) + 1
    for (ux, uy) in rays:
        best = -1e30
        br = NAN
        for i in xrange(nst):
            r = rmin + i * step
            v = _bilin(px, W, H, cx + r * ux, cy + r * uy)
            if v == v and v > best:
                best = v
                br = r
        if br == br:
            out.append((br, ux, uy))
    return out


def ring_estimate(px, W, H, cx, cy, rg, px_um):
    """-> (cx', cy', ring radius px, n_rays used). Median ray-peak radius; optional one-step centre refinement to the
    mean of the inlier peak points (|r - median| <= 40 % of the median), shift capped at max_centre_shift_x_radius x R."""
    n = int(rg["n_rays"])
    rays = [(math.cos(2 * math.pi * k / n), math.sin(2 * math.pi * k / n)) for k in range(n)]
    rmin = float(rg["r_min_px"]); rmax = float(rg["r_max_um"]) / px_um; step = float(rg["r_step_px"])
    pk = ray_peaks(px, W, H, cx, cy, rays, rmin, rmax, step)
    if len(pk) < max(3, n // 2):
        return cx, cy, NAN, len(pk)
    R = _median([p[0] for p in pk])
    if bool(rg.get("refine_centre", True)) and R > rmin + step:
        inl = [p for p in pk if abs(p[0] - R) <= 0.4 * R]
        if len(inl) >= max(3, n // 2):
            dx = sum(p[0] * p[1] for p in inl) / len(inl)
            dy = sum(p[0] * p[2] for p in inl) / len(inl)
            cap = float(rg.get("max_centre_shift_x_radius", 0.5)) * R
            d = math.hypot(dx, dy)
            if d > cap and d > 0:
                dx *= cap / d; dy *= cap / d
            nx, ny = cx + dx, cy + dy
            pk2 = ray_peaks(px, W, H, nx, ny, rays, rmin, rmax, step)
            if len(pk2) >= max(3, n // 2):
                return nx, ny, _median([p[0] for p in pk2]), len(pk2)
    return cx, cy, R, len(pk)


def make_ring_radius_fn(ring_px, W, H, spots_by_frame, px_um, rg):
    """ring mode pass 1 (per frame): ring radius + refined centre of every spot."""
    def fn(t):
        Sp = ring_px[t]
        out = []
        for s in spots_by_frame.get(t, []):
            x, y, R, nr = ring_estimate(Sp, W, H, s["x"], s["y"], rg, px_um)
            out.append((s, x, y, R))
        return out
    return fn


def make_ring_readout_fn(frames_px, W, H, spots_by_frame, px_um, P, rg):
    """ring mode pass 2 (per frame): band mean |d - R| <= hw per channel; background = median of the annulus
    R + hw + a_in < d <= R + hw + a_out around the ring centre, excluding the discs d <= R_o + hw of all spots of the frame."""
    ro = P["readout"]
    a_in = ro["annulus_in_um"] / px_um
    a_out = ro["annulus_out_um"] / px_um
    hw = float(rg["band_halfwidth_px"])

    def bounds(cx, cy, r):
        return (max(0, int(math.floor(cx - r))), min(W - 1, int(math.ceil(cx + r))),
                max(0, int(math.floor(cy - r))), min(H - 1, int(math.ceil(cy + r))))

    def fn(t):
        sp = spots_by_frame.get(t, [])
        Rp, Gp = frames_px[t]
        occ = jzeros(W * H, 'b')
        for s in sp:
            cx, cy, ro_ = s["rx"], s["ry"], s["band_R"] + hw
            x0, x1, y0, y1 = bounds(cx, cy, ro_)
            r2 = ro_ * ro_
            for yy in xrange(y0, y1 + 1):
                dy2 = (yy - cy) ** 2
                row = yy * W
                for xx in xrange(x0, x1 + 1):
                    if (xx - cx) ** 2 + dy2 <= r2:
                        occ[row + xx] = 1
        out = []
        for s in sp:
            cx, cy, R = s["rx"], s["ry"], s["band_R"]
            rin, rout = max(0.0, R - hw), R + hw
            bi, bo = rout + a_in, rout + a_out
            x0, x1, y0, y1 = bounds(cx, cy, bo + 1.0)
            rin2, rout2, bi2, bo2 = rin * rin, rout * rout, bi * bi, bo * bo
            sr = sg = 0.0
            nin = 0
            ar, ag = [], []
            for yy in xrange(y0, y1 + 1):
                dy2 = (yy - cy) ** 2
                row = yy * W
                for xx in xrange(x0, x1 + 1):
                    d2 = (xx - cx) ** 2 + dy2
                    k = row + xx
                    if rin2 <= d2 <= rout2:
                        sr += Rp[k]; sg += Gp[k]; nin += 1
                    elif bi2 < d2 <= bo2 and occ[k] == 0:
                        ar.append(Rp[k]); ag.append(Gp[k])
            if nin == 0:
                continue
            Rm, Gm = sr / nin, sg / nin
            if len(ar) >= 5:
                Rb, Gb = _median(ar), _median(ag)
            else:
                Rb = Gb = NAN
            out.append(dict(track_id=s["track_id"], frame=t, x=cx, y=cy, radius_px=R, quality=s["quality"],
                            R_mean=Rm, G_mean=Gm, R_bg=Rb, G_bg=Gb, R_net=Rm - Rb, G_net=Gm - Gb, n_annulus=len(ar),
                            n_band=nin, x_det=s["x"], y_det=s["y"], radius_raw_px=s["ring_R"]))
        return out
    return fn


def smooth_track_radii(spots, k, fallback):
    """per track: band radius = median of the per-spot ring radii within +-k frames (NaN radii skipped)."""
    by_t = {}
    for s in spots:
        by_t.setdefault(s["track_id"], []).append(s)
    for tid, ss in by_t.items():
        ss.sort(key=lambda s: s["frame"])
        for s in ss:
            v = [o["ring_R"] for o in ss if abs(o["frame"] - s["frame"]) <= k and _isfinite(o["ring_R"])]
            s["band_R"] = _median(v) if v else fallback


# ------------------------------------------------------------------------------------------------ candidates
def jump_at_midpoints(rows, res):
    """largest displacement between the two detections bracketing t0_R or t0_G (px); NaN if none bracket."""
    fr = [r["frame"] for r in rows]
    best = NAN
    for k in ("t0_R", "t0_G"):
        t0 = res.get(k)
        if not _isfinite(t0):
            continue
        i = 0
        while i < len(fr) and fr[i] < t0:
            i += 1
        if 0 < i < len(fr):
            a, b = rows[i - 1], rows[i]
            d = math.hypot(b["x"] - a["x"], b["y"] - a["y"])
            if not _isfinite(best) or d > best:
                best = d
    return best


def odd(n):
    n = int(n)
    return n if n % 2 == 1 else n + 1


def crop_box(rows, R, W, H, px_um, P):
    cP = P["crop"]
    n = odd(round(cP["crop_um"] / px_um))
    cap = odd(round(cP["crop_max_um"] / px_um))
    xs = [r["x"] for r in rows]
    ys = [r["y"] for r in rows]
    Rr = R if _isfinite(R) else P["object_radius_um"] / px_um
    need_w = int(math.ceil(max(xs) - min(xs) + 2 * (Rr + 3)))
    need_h = int(math.ceil(max(ys) - min(ys) + 2 * (Rr + 3)))
    w = min(max(n, need_w), cap, W)
    h = min(max(n, need_h), cap, H)
    xm, ym = _median(xs), _median(ys)
    x0 = int(_clip(int(round(xm - (w - 1) / 2.0)), 0, W - w))
    y0 = int(_clip(int(round(ym - (h - 1) / 2.0)), 0, H - h))
    return x0, y0, w, h


def sachet_settings(P, px_um, psf_detect):
    """(PSF_SIGMA, line_length_min) written to seeds.csv: preset 'sachet' block, else the detection values."""
    sp = P.get("sachet", {}) or {}
    ps = sp.get("psf_sigma_px", psf_detect)
    if ps in (None, "auto"):
        ps = psf_detect
    return float(ps), int(sp.get("line_length_min", P["crop"].get("line_length_min", 13)))


def line_length(radius_px, P):
    mn = int(P.get("_line_length_min", P["crop"].get("line_length_min", 13)))
    if not _isfinite(radius_px):
        radius_px = P["object_radius_um"] / P["_px_um"]
    return max(mn, int(math.ceil(1.4 * radius_px + 4)))


# ------------------------------------------------------------------------------------------------ outputs
def write_csv(path, header, rows):
    f = open(path, "wb")
    try:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(h, "") if isinstance(r.get(h, ""), basestring) else fnum(r.get(h)) for h in header])
    finally:
        f.close()


def to_byte(fp, lo, hi):
    a = fp.duplicate()
    a.subtract(lo)
    a.multiply(255.0 / max(hi - lo, 1e-9))
    a.min(0.0)
    a.max(255.0)
    return a.convertToByteProcessor(False)


def write_map(out_dir, frames, cands, W, H, px_um, title):
    tm0 = mip([fr[0] for fr in frames])
    tm1 = mip([fr[1] for fr in frames])
    lo0, hi0 = stack_percentiles([tm0], [1.0, 99.8])
    lo1, hi1 = stack_percentiles([tm1], [1.0, 99.8])
    b0, b1 = to_byte(tm0, lo0, hi0), to_byte(tm1, lo1, hi1)
    cp = ColorProcessor(W, H)
    cp.setRGB(b0.getPixels(), b1.getPixels(), b0.getPixels())
    k = max(1, int(math.ceil(900.0 / max(W, H))))
    cp.setInterpolationMethod(ImageProcessor.NONE)
    big = cp.resize(W * k, H * k)
    bar = 40
    canvas = ColorProcessor(W * k, H * k + bar)
    canvas.setColor(Color.BLACK)
    canvas.fill()
    canvas.insert(big, 0, bar)
    imp = ImagePlus("candidates_map", canvas)
    ov = Overlay()
    fnt = Font("SansSerif", Font.BOLD, 14)
    for c in cands:
        col = PARTIAL_COLOR if c["partial"] else Color.YELLOW
        roi = Roi(c["crop_x0"] * k, c["crop_y0"] * k + bar, c["crop_w"] * k, c["crop_h"] * k)
        roi.setStrokeColor(col)
        roi.setStrokeWidth(2)
        ov.add(roi)
        tr = TextRoi(c["crop_x0"] * k + 3, c["crop_y0"] * k + bar + 2, str(int(c["candidate_id"][1:])), fnt)
        tr.setStrokeColor(col)
        try:
            tr.setFillColor(Color(0, 0, 0, 170))
        except Exception:
            pass
        ov.add(tr)
        m = Roi(int(round(c["x_median"] * k)) - 2, int(round(c["y_median"] * k)) + bar - 2, 5, 5)
        m.setStrokeColor(Color.CYAN)
        ov.add(m)
    # scale bar 2 um
    Lpx = 2.0 / px_um * k
    ln = Line(10, H * k + bar - 12, 10 + Lpx, H * k + bar - 12)
    ln.setStrokeColor(Color.WHITE)
    ln.setStrokeWidth(3)
    ov.add(ln)
    t1 = TextRoi(4, 2, "%s: %d candidate(s); yellow = crop box, red-orange = partial; number = C###" % (title, len(cands)),
                 Font("SansSerif", Font.PLAIN, 13))
    t1.setStrokeColor(Color.WHITE)
    ov.add(t1)
    t2 = TextRoi(4, 20, "time max projection, Rab5 magenta / Rab7 green; bar 2 um", Font("SansSerif", Font.PLAIN, 12))
    t2.setStrokeColor(Color.LIGHT_GRAY)
    ov.add(t2)
    imp.setOverlay(ov)
    flat = imp.flatten()
    IJ.saveAs(flat, "PNG", os.path.join(out_dir, "candidates_map.png"))
    # .tif: 2-channel time-MIP on the analysis grid with the boxes as an (editable) overlay
    tif = make_hyperstack("candidates_map", [[tm0, tm1]], px_um, 1.0)
    ov2 = Overlay()
    for c in cands:
        roi = Roi(c["crop_x0"], c["crop_y0"], c["crop_w"], c["crop_h"])
        roi.setStrokeColor(PARTIAL_COLOR if c["partial"] else Color.YELLOW)
        roi.setName(c["candidate_id"])
        ov2.add(roi)
        tr = TextRoi(c["crop_x0"] + 1, c["crop_y0"] + 1, c["candidate_id"], Font("SansSerif", Font.PLAIN, 9))
        tr.setStrokeColor(Color.YELLOW)
        ov2.add(tr)
    tif.setOverlay(ov2)
    IJ.saveAsTiff(tif, os.path.join(out_dir, "candidates_map.tif"))
    return flat


def crop_hyperstack(frames, x0, y0, w, h, f0, f1, px_um, dt, title):
    sub = []
    for t in range(f0, f1 + 1):
        fr = []
        for c in range(2):
            ip = frames[t][c].duplicate()
            ip.setRoi(x0, y0, w, h)
            fr.append(ip.crop())
        sub.append(fr)
    return make_hyperstack(title, sub, px_um, dt)


SEED_HEADER = ["event_id", "crop_file", "pixel_um", "frame_interval_s", "seed_x", "seed_y", "seed_frame", "LINE_LENGTH",
               "PSF_SIGMA", "NUM_ANGLES", "preset", "source_image", "crop_x0", "crop_y0", "crop_f0", "crop_f1"]
RING_EXTRA_HEADER = ["x_det", "y_det", "radius_raw_px", "n_band", "n_annulus"]
TRACK_HEADER = ["track_id", "frame", "t_s", "x", "y", "radius_px", "quality", "R_mean", "G_mean", "R_bg", "G_bg", "R_net", "G_net"]
CAND_HEADER = ["candidate_id", "track_id", "frame_first", "frame_last", "n_detections", "x_median", "y_median", "radius_px",
               "ring_resolvable", "partial", "score", "r2_rab5", "r2_rab7", "A_rab5", "A_rab7", "t0_rab5_s", "t0_rab7_s",
               "tau_rab5_s", "tau_rab7_s", "dt0_s", "df_red_fraction", "max_step_px", "flags", "crop_x0", "crop_y0",
               "crop_w", "crop_h", "crop_f0", "crop_f1", "seed_x", "seed_y", "seed_frame"]


# ------------------------------------------------------------------------------------------------ main
def resolve_parameters(P):
    """apply dialog overrides to the preset dict; returns overrides dict."""
    ov = {}
    if projection_override and projection_override != "preset":
        P["projection"] = projection_override; ov["projection"] = projection_override
    if object_radius_um_in and object_radius_um_in > 0:
        P["object_radius_um"] = float(object_radius_um_in); ov["object_radius_um"] = float(object_radius_um_in)
    q = (quality_threshold_in or "preset").strip()
    if q.lower() != "preset":
        if q.lower() not in ("otsu", "otsu_log"):
            try:
                float(q)
            except ValueError:
                raise PipelineError("quality threshold must be 'preset', 'otsu' or a number, got '%s'" % q)
        P["trackmate"]["quality_threshold"] = q; ov["quality_threshold"] = q
    if linking_x_radius_in and linking_x_radius_in > 0:
        P["trackmate"]["linking_max_distance_x_radius"] = float(linking_x_radius_in); ov["linking_max_distance_x_radius"] = float(linking_x_radius_in)
    if max_frame_gap_in is not None and max_frame_gap_in >= 0:
        P["trackmate"]["max_frame_gap"] = int(max_frame_gap_in); ov["max_frame_gap"] = int(max_frame_gap_in)
    if min_track_frames_in and min_track_frames_in > 0:
        P["min_track_frames"] = int(min_track_frames_in); ov["min_track_frames"] = int(min_track_frames_in)
    for key, val in (("amp_sd_factor", amp_sd_factor_in), ("min_r2", min_r2_in), ("df_min", df_min_in)):
        if val and val > 0:
            P["rules"][key] = float(val); ov[key] = float(val)
    P["trackmate"]["detector"] = detector_name
    if detector_name != "LoG":
        ov["detector"] = detector_name
    dm = (detection_mode_in or "preset").strip().lower()
    if dm != "preset":
        P["detection_mode"] = dm; ov["detection_mode"] = dm
    P["detection_mode"] = str(P.get("detection_mode", "spot")).lower()
    if P["detection_mode"] not in ("spot", "ring"):
        raise PipelineError("detection_mode must be 'spot' or 'ring', got '%s'" % P["detection_mode"])
    return ov


def main():
    global MIN_LEN, PREF_LEN, AMP_SD_FACTOR, MIN_R2, DF_MIN, RING_SIGMA_FACTOR
    T_ALL = time.time()
    RT = {}
    warnings = []
    n_threads = n_threads_in if n_threads_in and n_threads_in > 0 else Runtime.getRuntime().availableProcessors()
    out_dir = str(output_dir)
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir)
    pfile = find_presets_file(presets_file)
    P = load_preset(pfile, preset_name)
    P = json.loads(json.dumps(P))  # deep copy
    overrides = resolve_parameters(P)
    P["_detector"] = detector_name

    # ---------------- input
    t0 = time.time()
    if use_current_image:
        imp = WindowManager.getCurrentImage()
        if imp is None:
            raise PipelineError("'Use the current image' is ticked but no image is open")
        fi = imp.getOriginalFileInfo()
        in_path = os.path.join(fi.directory, fi.fileName) if (fi is not None and fi.directory) else imp.getTitle()
    else:
        if input_file is None or not os.path.isfile(str(input_file)):
            raise PipelineError("no input file given (or file not found): %s" % input_file)
        in_path = str(input_file)
        imp = open_input(in_path)
    C, Z, T = imp.getNChannels(), imp.getNSlices(), imp.getNFrames()
    if T == 1 and Z > 1 and P["projection"] == "none":
        warnings.append("single time point with %d slices and projection 'none': slices interpreted as frames" % Z)
        imp.setDimensions(C, 1, Z)
        C, Z, T = imp.getNChannels(), imp.getNSlices(), imp.getNFrames()
    if T < 2:
        raise PipelineError("the image has no time axis (C=%d, Z=%d, T=%d); SACHET needs a time-lapse. Fix the "
                            "dimensions with Image > Hyperstacks > Re-order Hyperstack." % (C, Z, T))
    if C < 2 or max(rab5_channel, rab7_channel) >= C or min(rab5_channel, rab7_channel) < 0 or rab5_channel == rab7_channel:
        raise PipelineError("need two different channels; image has %d channel(s), Rab5 = %d, Rab7 = %d (0-based)" % (C, rab5_channel, rab7_channel))
    raw_px = pixel_um_in if (pixel_um_in and pixel_um_in > 0) else pixel_size_um(imp)
    if raw_px is None or raw_px <= 0 or raw_px == 1.0 and (imp.getCalibration().getUnit() or "") in ("pixel", "pixels", ""):
        raise PipelineError("the image has no spatial calibration; enter the raw pixel size (um) in the dialog")
    dt = frame_interval_in if (frame_interval_in and frame_interval_in > 0) else imp.getCalibration().frameInterval
    if not dt or dt <= 0:
        raise PipelineError("the image has no frame interval; enter it (s) in the dialog")
    raw_dims = dict(width=imp.getWidth(), height=imp.getHeight(), channels=C, slices=Z, frames=T, bit_depth=imp.getBitDepth())
    RT["open_s"] = time.time() - t0

    # ---------------- preprocessing parameters
    bf = P.get("bin_factor", 1)
    if bf == "auto":
        b = max(1, int(round(P["object_radius_um"] / (raw_px * 5.0))))
    elif bf == "target":
        b = max(1, int(round(float(P["target_pixel_um"]) / raw_px)))
    else:
        b = max(1, int(bf))
    px_um = raw_px * b
    P["_px_um"] = px_um
    psf = P.get("psf_sigma_px")
    if psf in (None, "auto"):
        psf = float(P["psf_sigma_um"]) / px_um
    psf = float(psf)
    sachet_psf, P["_line_length_min"] = sachet_settings(P, px_um, psf)
    projection = P["projection"] if Z > 1 else "none"
    if Z > 1 and P["projection"] == "none":
        raise PipelineError("preset projection is 'none' but the image has %d z slices; choose mip or bestfocus3" % Z)
    gs = float(P.get("gaussian_sigma_px", 0.0))
    obj_r_px = P["object_radius_um"] / px_um
    if obj_r_px < 3 or obj_r_px > 7:
        warnings.append("object radius = %.2f px on the analysis grid (SACHET works best at 4-6 px); consider another bin factor" % obj_r_px)
    rules = P["rules"]
    MIN_LEN = int(P["min_track_frames"]); PREF_LEN = int(rules.get("pref_len", 10))
    AMP_SD_FACTOR = float(rules["amp_sd_factor"]); MIN_R2 = float(rules["min_r2"]); DF_MIN = float(rules["df_min"])
    RING_SIGMA_FACTOR = float(rules.get("ring_sigma_factor", 3.0))
    if P["detection_mode"] == "ring":
        # ring mode: radius_px is the ring (ridge) radius, not an outer half-max radius -> own factor (FORMATS.md 3.11)
        RING_SIGMA_FACTOR = float(ring_params(P).get("ring_sigma_factor", 2.0))
    log("input %s: %dx%d, C=%d Z=%d T=%d, raw pixel %.4f um, dt %.3f s; preset %s -> projection %s, Gaussian %.2f px, bin %d "
        "(analysis pixel %.4f um), psf sigma %.3f px, object radius %.2f px" %
        (os.path.basename(in_path), raw_dims["width"], raw_dims["height"], C, Z, T, raw_px, dt, preset_name, projection, gs, b, px_um, psf, obj_r_px))

    # ---------------- preprocessing
    t0 = time.time()
    frames = preprocess(imp, [rab5_channel, rab7_channel], projection, gs, b, raw_dims)
    W, H = frames[0][0].getWidth(), frames[0][0].getHeight()
    RT["preprocess_s"] = time.time() - t0
    t0 = time.time()
    ana = make_hyperstack("analysis_image", frames, px_um, dt)
    IJ.saveAsTiff(ana, os.path.join(out_dir, "analysis_image.tif"))
    # detection image
    lohi = []
    det_frames = []
    for c in range(2):
        lohi.append(stack_percentiles([fr[c] for fr in frames], [1.0, 99.8]))
    for fr in frames:
        s = FloatProcessor(W, H)
        for c in range(2):
            a = fr[c].duplicate()
            a.subtract(lohi[c][0])
            a.multiply(1.0 / max(lohi[c][1] - lohi[c][0], 1e-12))
            a.min(0.0)
            s.copyBits(a, 0, 0, Blitter.ADD)
        det_frames.append([s])
    ring_mode = P["detection_mode"] == "ring"
    rg = ring_params(P) if ring_mode else None
    ring_info = None
    sum_frames = det_frames
    if ring_mode:
        if detector_name == "LoG":
            filled, ring_info = ring_fill_frames([d[0] for d in det_frames], rg, px_um, obj_r_px)
        else:
            filled, ring_info = [d[0] for d in det_frames], dict(method="none (Cellpose detector)")
        det_frames = [[f_] for f_ in filled]
    det = make_hyperstack("detection_image", det_frames, px_um, dt, nc=1)
    det.setDimensions(1, 1, T)
    IJ.saveAsTiff(det, os.path.join(out_dir, "detection_image.tif"))
    RT["save_images_s"] = time.time() - t0
    if not use_current_image:
        imp.close()

    # ---------------- TrackMate
    log("TrackMate (%s) on %d frames ..." % (detector_name, T))
    spots, tm_info, RT["detection_s"], RT["tracking_s"] = run_trackmate(det, P, detector_name, cellpose_python, n_threads)
    log("%d raw spots, quality threshold %.4g, %d spots in %d tracks" % (tm_info["n_raw_spots"], tm_info["quality_threshold"],
                                                                        tm_info["n_spots_in_tracks"], tm_info["n_tracks"]))

    # ---------------- read-out
    t0 = time.time()
    by_frame = {}
    r_meas_default = P["object_radius_um"] / px_um
    for s in spots:
        s["x"] = s["x_um"] / px_um
        s["y"] = s["y_um"] / px_um
        s["r_meas"] = (s["radius_um"] / px_um) if detector_name == "Cellpose" else r_meas_default
        by_frame.setdefault(s["frame"], []).append(s)
    frames_px = [[fr[0].getPixels(), fr[1].getPixels()] for fr in frames]
    if not ring_mode:
        det_px = [d[0].getPixels() for d in det_frames]
        fn = make_readout_fn(frames_px, det_px, W, H, by_frame, px_um, P)
        per = parallel_map(fn, sorted(by_frame.keys()), n_threads)
    else:
        ring_px = [d[0].getPixels() for d in sum_frames]
        per1 = parallel_map(make_ring_radius_fn(ring_px, W, H, by_frame, px_um, rg), sorted(by_frame.keys()), n_threads)
        for fr_ in per1:
            for (s, x_, y_, R_) in fr_:
                s["rx"], s["ry"], s["ring_R"] = x_, y_, R_
        smooth_track_radii(spots, int(rg["radius_smooth_frames"]), obj_r_px)
        per = parallel_map(make_ring_readout_fn(frames_px, W, H, by_frame, px_um, P, rg), sorted(by_frame.keys()), n_threads)
    rows = [r for fr in per for r in fr]
    for r in rows:
        r["t_s"] = r["frame"] * dt
    rows.sort(key=lambda r: (r["track_id"], r["frame"]))
    write_csv(os.path.join(out_dir, "tracks.csv"), TRACK_HEADER + (RING_EXTRA_HEADER if ring_mode else []), rows)
    RT["readout_s"] = time.time() - t0

    # ---------------- classification
    t0 = time.time()
    tracks = {}
    for r in rows:
        tracks.setdefault(r["track_id"], []).append(r)
    tids = sorted(tracks.keys())

    def classify(tid):
        rr = [dict(frame=r["frame"], R=r["R_net"], G=r["G_net"], eq_radius_px=r["radius_px"]) for r in tracks[tid]]
        return conversion_score(rr, psf)
    results = parallel_map(classify, tids, n_threads)
    res_by_tid = dict(zip(tids, results))
    RT["classify_s"] = time.time() - t0
    n_ge = sum(1 for r in results if r["n_valid"] >= MIN_LEN)
    reasons = {}
    for r in results:
        if r["n_valid"] >= MIN_LEN and not r["is_candidate"]:
            for x in r["reject_reason"].split(";"):
                reasons[x] = reasons.get(x, 0) + 1

    # ---------------- candidates
    t0 = time.time()
    cands = []
    require_rr = bool(rules.get("require_ring_resolvable", False))
    fl = P["flags"]
    for tid in tids:
        res = res_by_tid[tid]
        if not res["is_candidate"]:
            continue
        if require_rr and not res["ring_resolvable"]:
            continue
        tr = [r for r in tracks[tid] if _isfinite(r["R_net"]) and _isfinite(r["G_net"])]
        tr.sort(key=lambda r: r["frame"])
        allr = sorted(tracks[tid], key=lambda r: r["frame"])
        steps = [math.hypot(b_["x"] - a_["x"], b_["y"] - a_["y"]) for a_, b_ in zip(allr[:-1], allr[1:])]
        jump = jump_at_midpoints(tr, res)
        flags = []
        if min(res["tau_R"], res["tau_G"]) <= fl.get("step_tau_frames", 0.31): flags.append("STEP-LIKE")
        if _isfinite(jump) and jump > fl.get("jump_at_midpoint_px", 3.0): flags.append("JUMP-AT-MIDPOINT")
        if res["dt0_frames"] < 0: flags.append("RAB7-BEFORE-RAB5")
        if res["partial"]: flags.append("PARTIAL")
        if not res["ring_resolvable"]: flags.append("PUNCTUM")
        x0, y0, w, h = crop_box(allr, res["eq_radius_px"], W, H, px_um, P)
        ff, lf = allr[0]["frame"], allr[-1]["frame"]
        pad = int(P["crop"]["pad_frames"])
        cands.append(dict(track_id=tid, frame_first=ff, frame_last=lf, n_detections=res["n_valid"],
                          x_median=_median([r["x"] for r in allr]), y_median=_median([r["y"] for r in allr]),
                          radius_px=res["eq_radius_px"], ring_resolvable=res["ring_resolvable"], partial=res["partial"],
                          score=res["score"], r2_rab5=res["r2_R"], r2_rab7=res["r2_G"], A_rab5=res["A_R"], A_rab7=res["A_G"],
                          t0_rab5_s=res["t0_R"] * dt, t0_rab7_s=res["t0_G"] * dt, tau_rab5_s=res["tau_R"] * dt,
                          tau_rab7_s=res["tau_G"] * dt, dt0_s=res["dt0_frames"] * dt, df_red_fraction=res["df"],
                          max_step_px=max(steps) if steps else 0.0, flags=";".join(flags), crop_x0=x0, crop_y0=y0,
                          crop_w=w, crop_h=h, crop_f0=max(0, ff - pad), crop_f1=min(T - 1, lf + pad),
                          seed_x=allr[0]["x"], seed_y=allr[0]["y"], seed_frame=ff))
    cands.sort(key=lambda c: -c["score"])
    for i, c in enumerate(cands):
        c["candidate_id"] = "C%03d" % (i + 1)
    write_csv(os.path.join(out_dir, "candidates.csv"), CAND_HEADER, cands)
    title = os.path.splitext(os.path.basename(in_path))[0]
    flat = write_map(out_dir, frames, cands, W, H, px_um, title)
    RT["candidates_map_s"] = time.time() - t0

    # ---------------- provisional pre-run crops
    t0 = time.time()
    n_crops = 0
    if write_prerun_crops:
        pdir = os.path.join(out_dir, "prerun_crops")
        if not os.path.isdir(pdir):
            os.makedirs(pdir)
        seeds = []
        for c in cands:
            cimp = crop_hyperstack(frames, c["crop_x0"], c["crop_y0"], c["crop_w"], c["crop_h"], c["crop_f0"], c["crop_f1"],
                                   px_um, dt, c["candidate_id"])
            IJ.saveAsTiff(cimp, os.path.join(pdir, c["candidate_id"] + ".tif"))
            n_crops += 1
            seeds.append(dict(event_id=c["candidate_id"], crop_file=c["candidate_id"] + ".tif", pixel_um=px_um,
                              frame_interval_s=dt, seed_x=c["seed_x"] - c["crop_x0"],
                              seed_y=c["seed_y"] - c["crop_y0"], seed_frame=c["seed_frame"] - c["crop_f0"],
                              LINE_LENGTH=line_length(c["radius_px"], P), PSF_SIGMA=sachet_psf,
                              NUM_ANGLES=int(P["crop"].get("num_angles", NUM_ANGLES_DEFAULT)), preset=preset_name,
                              source_image=in_path, crop_x0=c["crop_x0"], crop_y0=c["crop_y0"], crop_f0=c["crop_f0"],
                              crop_f1=c["crop_f1"]))
        write_csv(os.path.join(pdir, "seeds.csv"), SEED_HEADER, seeds)
    RT["prerun_crops_s"] = time.time() - t0
    RT["total_s"] = time.time() - T_ALL

    # ---------------- run log
    pub = dict((k, v) for k, v in P.items() if not k.startswith("_"))
    runlog = dict(script=SCRIPT_NAME, script_version=SCRIPT_VERSION, date_iso=datetime.datetime.now().isoformat(),
                  input_path=in_path, input_title=imp.getTitle(), used_open_image=bool(use_current_image), output_dir=out_dir,
                  preset_name=preset_name, preset_file=pfile, preset=pub, overrides=overrides,
                  raw_pixel_um=raw_px, analysis_pixel_um=px_um, bin_factor=b, gaussian_sigma_px=gs, projection=projection,
                  psf_sigma_px=psf, sachet_psf_sigma_px=sachet_psf, sachet_line_length_min=P["_line_length_min"],
                  coordinate_convention="pixel index everywhere (pixel i centred at x = i), incl. seeds.csv and SACHET outputs",
                  raw_mapping="raw_index = (analysis_index + 0.5) * bin_factor - 0.5; raw box x0 = analysis x0 * bin_factor",
                  object_radius_um=P["object_radius_um"], object_radius_px=obj_r_px,
                  frame_interval_s=dt, raw_dims=raw_dims, analysis_dims=dict(width=W, height=H, channels=2, frames=T),
                  rab5_channel=rab5_channel, rab7_channel=rab7_channel,
                  channel_order_in_outputs=["Rab5", "Rab7"],
                  detection_mode=P["detection_mode"],
                  detection_image=dict(method="sum over channels of clip((I - p1)/(p99.8 - p1), 0, inf)" +
                                       ((", then ring fill: %s" % json.dumps(json_clean(ring_info), sort_keys=True)) if ring_mode else ""),
                                       lo=[lohi[0][0], lohi[1][0]], hi=[lohi[0][1], lohi[1][1]]),
                  ring_readout=(dict(json_clean(rg), band="|d - R| <= band_halfwidth_px around the refined ring centre",
                                     background="median of R + hw + annulus_in < d <= R + hw + annulus_out, other spots' discs d <= R + hw excluded",
                                     radius="median over n_rays of the radial-profile peak on the unfilled summed image; median over +-radius_smooth_frames along the track")
                                if ring_mode else None),
                  detector=dict(name=detector_name, settings=tm_info["detector_settings"],
                                quality_threshold_rule=tm_info["quality_threshold_rule"],
                                quality_threshold=tm_info["quality_threshold"],
                                measurement_disc_radius_px=("ring band" if ring_mode else (r_meas_default if detector_name == "LoG" else "spot radius"))),
                  tracker=dict(name="SparseLAPTracker", settings=tm_info["tracker_settings"]),
                  rules=dict(MIN_LEN=MIN_LEN, PREF_LEN=PREF_LEN, AMP_SD_FACTOR=AMP_SD_FACTOR, MIN_R2=MIN_R2, DF_MIN=DF_MIN,
                             RING_SIGMA_FACTOR=RING_SIGMA_FACTOR, require_ring_resolvable=require_rr,
                             fit="ImageJ CurveFitter custom formula, 15 starts, restarts %d" % FIT_RESTARTS),
                  counts=dict(n_raw_spots=tm_info["n_raw_spots"], n_spots_after_threshold=tm_info["n_spots_after_threshold"],
                              n_spots_in_tracks=tm_info["n_spots_in_tracks"], n_tracks=tm_info["n_tracks"],
                              n_tracks_ge_min_frames=n_ge, n_candidates=len(cands),
                              n_partial=sum(1 for c in cands if c["partial"]),
                              n_ring_resolvable=sum(1 for c in cands if c["ring_resolvable"]),
                              n_prerun_crops=n_crops, reject_reasons_tracks_ge_min=reasons),
                  runtimes_s=dict((k, round(v, 2)) for k, v in RT.items()), threads=n_threads, warnings=warnings)
    f = open(os.path.join(out_dir, "run_log.json"), "w")
    try:
        f.write(json.dumps(json_clean(runlog), indent=1, sort_keys=True))
    finally:
        f.close()
    for w_ in warnings:
        log("WARNING: " + w_)
    log("done: %d tracks (%d >= %d frames), %d candidates (%d partial, %d ring-resolvable) in %.1f s -> %s" %
        (tm_info["n_tracks"], n_ge, MIN_LEN, len(cands), runlog["counts"]["n_partial"], runlog["counts"]["n_ring_resolvable"],
         RT["total_s"], out_dir))
    if not headless():
        flat.setTitle("SACHET candidates - " + title)
        flat.show()


def release_imagej_threads():
    """Headless only: ImageJ's shared ThreadUtil executor (used by GaussianBlur) keeps non-daemon worker threads alive
    for 120 s after each use, which keeps a headless JVM from exiting. Shut it down at the end of a headless run (never
    in a GUI session, where later filters still need it)."""
    if headless():
        try:
            from ij.util import ThreadUtil
            ThreadUtil.threadPoolExecutor.shutdown()
        except Exception:
            pass


try:
    try:
        main()
    except PipelineError, e:
        IJ.log("[SACHET 1] ERROR: " + str(e))
        if not headless():
            IJ.error("SACHET 1 - Find candidates", str(e))
        else:
            print("SACHET 1 ERROR: " + str(e))
finally:
    release_imagej_threads()
