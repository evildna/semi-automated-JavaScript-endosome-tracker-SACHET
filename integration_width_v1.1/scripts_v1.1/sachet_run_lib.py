# -*- coding: utf-8 -*-
"""sachet_run_lib.py -- shared Jython (Python 2.7) module of the SACHET Fiji pipeline, version 1.0.0.

Used by SACHET_2_PreRun_SACHET.py, SACHET_3_Review_Candidates.py and SACHET_5_Detailed_SACHET.py. It is a LIBRARY,
not a menu command (running it from the menu only prints this notice).

Contents
  find_sachet_dir()          locate the folder that holds this module and SACHET_Endosome_Tracking_pipeline.js
  read_csv / write_csv       small CSV helpers (write is atomic: temp file + rename)
  run_sachet(...)            run SACHET_Endosome_Tracking_pipeline.js on ONE crop through the SciJava ScriptService
  read_params / read_sachet_output
                             parse one SACHET output folder (Polygon Metric.csv, Values.csv, contours.csv, params.txt,
                             reseeds.csv) into per-frame lists (0-based crop frames, recording time in s)
  fit_arctan(t, y, sign)     arctan model with ImageJ CurveFitter (custom formula, parameters a,b,c,d), multi-start
  summarise_event(...)       one row of sachet_summary.csv / prerun_summary.csv
  trace_plot / save_plot_png per-event trace figure (ImageJ Plot -> PNG)
  run_events(...)            the loop shared by the pre-run (stage 2) and the detailed run (stage 5)

Conventions (docs/FORMATS.md): pipeline frames are 0-based; SACHET-native files keep the script's 1-based ImageJ frames.
seeds.csv seeds are passed to SACHET unchanged (FORMATS 3.2: ImageJ ROI convention). Measured on the synthetic benchmark
(A_snr08, truth rendered with pixel i centred at i): SACHET's contour vertices and centroids agree with the truth centre
to -0.004 / +0.016 px (mean signed x / y error), i.e. the plugin's OUTPUT coordinates (contours.csv, Polygon Metric
centroids) behave as pixel-index coordinates of the crop (the plugin samples with getInterpolatedValue, pixel centre at
integer i). The cards therefore map SACHET output to the analysis image as x_analysis = x_crop + crop_x0 (no 0.5 shift). Channel 1 = Rab5 = SACHET 'Red',
channel 2 = Rab7 = SACHET 'Green'. Times in the summaries are RECORDING times, t = (crop_f0 + crop_frame) x dt, so they
can be compared with candidates.csv.
Arctan model (every stage of the pipeline):
    Rab5 (falling):  y = a + b*(0.5 - atan((x - c)/d)/PI)
    Rab7 (rising):   y = a + b*(0.5 + atan((x - c)/d)/PI)
    a = offset, b = amplitude A (>= 0), c = midpoint t0, d = width tau; fitted to the min-max normalised trace
    (0..1), bounds as in candidate_rules.py: b in [0, 5], a in [-2, 2], tau in [0.3 dt, 2 W], t0 in [t1 - W/2, t2 + W/2]
    (W = observed time span); bounds enforced inside the formula (NaN outside), multi-start over t0 and tau.
"""
import os, sys, csv, math, time, json

from java.io import File
from java.lang import System, Float as JFloat, Integer as JInteger, Boolean as JBoolean, String as JString
from java.util import HashMap
from java.awt import Color
from jarray import array as jarray
from ij import IJ, ImagePlus
from ij.measure import CurveFitter
from ij.gui import Plot

LIB_VERSION = "1.1.0"
JS_NAME = "SACHET_Endosome_Tracking_pipeline_v1.1.js"   # v1.1 copy (12 Oct 2026): only this line and LIB_VERSION changed
NAN = float("nan")
COL_RAB5 = Color(0xc2, 0x18, 0x8f)
COL_RAB7 = Color(0x2e, 0x9e, 0x3f)

SUMMARY_COLS = ["event_id", "frames_tracked", "reseeds", "tau_rab5_s", "t0_rab5_s", "r2_rab5", "tau_rab7_s",
                "t0_rab7_s", "r2_rab7", "lag_s", "median_radius_um", "notes",
                # additions (after the interface columns)
                "A_rab5", "A_rab7", "mode", "runtime_s", "pixel_um", "frame_interval_s", "crop_f0", "seed_frame"]
PRERUN_EXTRA = ["tracked_frames", "crop_frames", "tracked_fraction", "lost_at_frame", "median_step_um", "max_step_um"]


# ----------------------------------------------------------------------------------------------------------------
# locating files
# ----------------------------------------------------------------------------------------------------------------
def candidate_dirs(extra=None):
    d = []
    if extra:
        d.extend([x for x in extra if x])
    p = System.getProperty("sachet.dir")
    if p:
        d.append(p)
    p = os.environ.get("SACHET_DIR")
    if p:
        d.append(p)
    ij = IJ.getDirectory("imagej")
    if ij:
        d.append(os.path.join(ij, "scripts", "Plugins", "SACHET"))
        d.append(os.path.join(ij, "Fiji.app", "scripts", "Plugins", "SACHET"))
        d.append(os.path.join(ij, "jars", "Lib"))
    try:
        d.append(os.path.dirname(os.path.abspath(__file__)))
    except NameError:
        pass
    return d


def find_js(extra=None):
    for d in candidate_dirs(extra):
        f = os.path.join(d, JS_NAME)
        if os.path.isfile(f):
            return f
    raise IOError("cannot find %s; copy it next to the SACHET scripts (Fiji.app/scripts/Plugins/SACHET/) or start "
                  "Fiji with -Dsachet.dir=<folder>" % JS_NAME)


def plugin_available():
    try:
        from java.lang import Class
        Class.forName("com.mycompany.lineinterpolate.PolarLines", False, IJ.getClassLoader())
        return True
    except Exception:
        try:
            from com.mycompany.lineinterpolate import PolarLines  # noqa
            return True
        except Exception:
            return False


# ----------------------------------------------------------------------------------------------------------------
# CSV helpers
# ----------------------------------------------------------------------------------------------------------------
def read_csv(path):
    if not os.path.isfile(path):
        return []
    f = open(path, "rb")
    try:
        rows = [dict((k.strip(), (v if v is not None else "")) for k, v in r.items() if k is not None)
                for r in csv.DictReader(f)]
    finally:
        f.close()
    return rows


def fmt(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, float):
        if v != v or v in (float("inf"), float("-inf")):
            return ""
        return "%.6g" % v
    if isinstance(v, unicode):
        return v.encode("utf-8")
    return str(v)


def write_csv(path, header, rows):
    tmp = path + ".tmp"
    f = open(tmp, "wb")
    try:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([fmt(r.get(k, "")) for k in header])
    finally:
        f.close()
    if os.path.exists(path):
        os.remove(path)          # os.rename does not overwrite on every platform
    os.rename(tmp, path)


def fnum(v, default=NAN):
    try:
        if v is None or v == "":
            return default
        return float(v)
    except Exception:
        return default


def inum(v, default=-1):
    x = fnum(v)
    return default if x != x else int(round(x))


def median(vals):
    v = sorted([x for x in vals if x == x])
    n = len(v)
    if n == 0:
        return NAN
    return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])


def ensure_dir(d):
    if not os.path.isdir(d):
        os.makedirs(d)
    return d


def add_run_log_key(run_dir, key, value):
    """FORMATS 3.3: later stages ADD one top-level key (stage2_prerun, stage3_review, stage5_detailed_sachet) to
    <run>/run_log.json and never touch the stage-1 keys. Silently skipped when run_log.json is absent/unreadable."""
    p = os.path.join(run_dir, "run_log.json")
    if not os.path.isfile(p):
        return False
    try:
        f = open(p, "rb"); d = json.load(f); f.close()
        d[key] = value
        f = open(p + ".tmp", "wb"); json.dump(d, f, indent=1); f.close()
        os.remove(p); os.rename(p + ".tmp", p)
        return True
    except Exception, e:
        IJ.log("run_log.json not updated: %s" % e)
        return False


# ----------------------------------------------------------------------------------------------------------------
# running SACHET
# ----------------------------------------------------------------------------------------------------------------
def run_sachet(script_service, js_path, stack_path, seed_x, seed_y, seed_frame, line_length, psf_sigma, num_angles,
               out_dir, interactive=False, auto_reseed=False, event_id="", max_consecutive_losses=10):
    """Run the pipeline SACHET script on one crop; blocks until it has finished. Returns runtime in s.
    seed_x/seed_y in crop pixels, seed_frame 0-based crop frame. ALL script inputs are passed so that no input
    dialog is shown."""
    ensure_dir(out_dir)
    m = HashMap()
    m.put("stack_path", JString(stack_path))
    m.put("seed_x", JFloat(float(seed_x)))
    m.put("seed_y", JFloat(float(seed_y)))
    m.put("seed_frame", JInteger(int(seed_frame)))
    m.put("line_length", JInteger(int(line_length)))
    m.put("psf_sigma", JFloat(float(psf_sigma)))
    m.put("num_angles", JInteger(int(num_angles)))
    m.put("out_dir", JString(out_dir))
    m.put("interactive", JBoolean(bool(interactive)))
    m.put("auto_reseed", JBoolean(bool(auto_reseed)))
    m.put("max_consecutive_losses", JInteger(int(max_consecutive_losses)))
    m.put("event_id", JString(event_id))
    m.put("close_when_done", JBoolean(True))
    t0 = time.time()
    fut = script_service.run(File(js_path), True, m)
    fut.get()
    return time.time() - t0


def read_params(path):
    out = {}
    if not os.path.isfile(path):
        return out
    for line in open(path, "rb"):
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        out[k.strip()] = v.split("#", 1)[0].strip()
    return out


def read_contours(path, roi_index=1):
    """{frame1: [(x, y), ...]} for one roi_index (1 = contour polygon; falls back to 0 when 1 is absent)."""
    by = {}
    for r in read_csv(path):
        f = inum(r.get("frame")); i = inum(r.get("roi_index"))
        by.setdefault(f, {}).setdefault(i, []).append((fnum(r.get("x")), fnum(r.get("y"))))
    out = {}
    for f, d in by.items():
        if roi_index in d:
            out[f] = d[roi_index]
        elif d:
            out[f] = d[sorted(d.keys())[0]]
    return out


def read_sachet_output(out_dir, crop_f0=0, dt=1.0, pixel_um=1.0):
    """Parse one SACHET output folder. Frames returned 0-based in CROP frames (frame0) and in the ANALYSIS image
    (frame_rec = crop_f0 + frame0); t_s = recording time. Returns None when nothing was tracked."""
    pm = read_csv(os.path.join(out_dir, "Polygon Metric.csv"))
    vals = read_csv(os.path.join(out_dir, "Values.csv"))
    par = read_params(os.path.join(out_dir, "params.txt"))
    rs = read_csv(os.path.join(out_dir, "reseeds.csv"))
    if not vals:
        return dict(n=0, params=par, reseeds=rs, frame0=[], frame_rec=[], t_s=[], red=[], green=[], cx=[], cy=[],
                    radius_px=[], area_px=[], contours={})
    geo = {}
    for r in pm:
        f = inum(r.get("frame"))
        cx = fnum(r.get("X Centroid-Hull")); cy = fnum(r.get("Y Centroid-Hull"))
        if cx != cx:
            cx = fnum(r.get("X Centroid")); cy = fnum(r.get("Y Centroid"))
        geo[f] = (cx, cy, fnum(r.get("Median Radius")), fnum(r.get("Area")))
    out = dict(frame0=[], frame_rec=[], t_s=[], red=[], green=[], cx=[], cy=[], radius_px=[], area_px=[])
    for r in sorted(vals, key=lambda q: fnum(q.get("frame_number"))):
        f1 = inum(r.get("frame_number"))
        g = geo.get(f1, (NAN, NAN, NAN, NAN))
        out["frame0"].append(f1 - 1)
        out["frame_rec"].append(crop_f0 + f1 - 1)
        out["t_s"].append((crop_f0 + f1 - 1) * dt)
        out["red"].append(fnum(r.get("Red")))
        out["green"].append(fnum(r.get("Green")))
        out["cx"].append(g[0]); out["cy"].append(g[1]); out["radius_px"].append(g[2]); out["area_px"].append(g[3])
    out["n"] = len(out["frame0"])
    out["params"] = par
    out["reseeds"] = rs
    out["contours"] = read_contours(os.path.join(out_dir, "contours.csv"))
    return out


# ----------------------------------------------------------------------------------------------------------------
# arctan fits (ImageJ CurveFitter)
# ----------------------------------------------------------------------------------------------------------------
def minmax(y):
    v = [q for q in y if q == q]
    if not v:
        return list(y)
    lo, hi = min(v), max(v)
    s = (hi - lo) if hi > lo else 1.0
    return [(q - lo) / s if q == q else NAN for q in y]


def atan_model(t, p, sign):
    """p = (a, b, c, d); sign -1 = Rab5 falling, +1 = Rab7 rising."""
    a, b, c, d = p
    return a + b * (0.5 + sign * math.atan((t - c) / d) / math.pi)


def fit_arctan(t, y, sign, dt=1.0):
    """Fit the arctan model to (t, y); y should be min-max normalised. Returns dict(off, A, t0, tau, r2, sd, sse,
    amp_win) or None when fewer than 6 finite points."""
    pts = [(a, b) for a, b in zip(t, y) if a == a and b == b]
    if len(pts) < 6:
        return None
    tt = [p[0] for p in pts]; yy = [p[1] for p in pts]
    t1, t2 = min(tt), max(tt); W = max(t2 - t1, dt)
    lo = [-2.0, 0.0, t1 - W / 2.0, 0.3 * dt]
    hi = [2.0, 5.0, t2 + W / 2.0, 2.0 * W]
    s = "-" if sign < 0 else "+"
    formula = ("y = a + b*(0.5 %s atan((x-c)/d)/PI); if (a<%r || a>%r || b<%r || b>%r || c<%r || c>%r || d<%r || d>%r) "
               "y = NaN;" % (s, lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], lo[3], hi[3]))
    xa = jarray(tt, "d"); ya = jarray(yy, "d")
    ymin = min(yy); A0 = max(max(yy) - ymin, 1e-3)
    best = None
    for k in range(5):
        c0 = t1 + (t2 - t1) * k / 4.0
        for d0 in (max(dt, 0.31 * dt), W / 6.0, W / 2.0):
            d0 = min(max(d0, 0.31 * dt), 2.0 * W * 0.999)
            p0 = [max(min(ymin, 1.9), -1.9), min(A0, 4.9), c0, d0]
            try:
                cf = CurveFitter(xa, ya)
                cf.setStatusAndEsc(None, False)
                cf.setMaxIterations(4000)
                cf.setRestarts(1)
                cf.doCustomFit(formula, jarray(p0, "d"), False)
                p = list(cf.getParams())[:4]
            except Exception:
                continue
            if any([(q != q) for q in p]):
                continue
            if not (lo[0] <= p[0] <= hi[0] and lo[1] <= p[1] <= hi[1] and lo[2] <= p[2] <= hi[2] and lo[3] <= p[3] <= hi[3]):
                continue
            res = [yv - atan_model(tv, p, sign) for tv, yv in zip(tt, yy)]
            sse = sum([r * r for r in res])
            if best is None or sse < best[1]:
                best = (p, sse, res)
    if best is None:
        return None
    p, sse, res = best
    ym = sum(yy) / len(yy)
    sst = sum([(q - ym) ** 2 for q in yy])
    n = len(yy); ddof = min(4, n - 1)
    sd = math.sqrt(sum([(r - sum(res) / n) ** 2 for r in res]) / max(n - ddof, 1))
    amp_win = abs(atan_model(t1, p, sign) - atan_model(t2, p, sign))
    return dict(off=p[0], A=p[1], t0=p[2], tau=p[3], r2=(1.0 - sse / sst) if sst > 0 else 0.0, sd=sd, sse=sse,
                amp_win=amp_win)


# ----------------------------------------------------------------------------------------------------------------
# per-event summary
# ----------------------------------------------------------------------------------------------------------------
def summarise_event(ev, out, mode, runtime_s, crop_frames=None):
    """ev: a seeds.csv row (dict); out: read_sachet_output(). Returns (row, fitR, fitG, normalised traces)."""
    dt = fnum(ev.get("frame_interval_s"), 1.0)
    px = fnum(ev.get("pixel_um"), 1.0)
    f0 = inum(ev.get("crop_f0"), 0)
    seedf = inum(ev.get("seed_frame"), 0)
    row = dict((k, "") for k in SUMMARY_COLS + PRERUN_EXTRA)
    row.update(event_id=ev.get("event_id", ""), mode=mode, runtime_s=runtime_s, pixel_um=px, frame_interval_s=dt,
               crop_f0=f0, seed_frame=seedf)
    notes = []
    n = out["n"] if out else 0
    row["frames_tracked"] = n
    row["tracked_frames"] = n
    rs = out.get("reseeds", []) if out else []
    row["reseeds"] = len([r for r in rs if r.get("kind") in ("manual_reseed", "auto_skip")])
    ncorr = len([r for r in rs if r.get("kind") == "correction"])
    if ncorr:
        notes.append("%d frame corrections" % ncorr)
    par = out.get("params", {}) if out else {}
    if crop_frames is None:
        crop_frames = inum(par.get("n_frames_stack"), -1)
    row["crop_frames"] = crop_frames
    avail = (crop_frames - seedf) if crop_frames > 0 else -1
    row["tracked_fraction"] = (float(n) / avail) if avail > 0 else NAN
    lost0 = inum(par.get("lost_at_frame0"), -1)
    row["lost_at_frame"] = (f0 + lost0) if lost0 >= 0 else -1
    fitR = fitG = None
    yR = yG = []
    if n > 0:
        steps = []
        for i in range(1, n):
            if out["frame0"][i] - out["frame0"][i - 1] == 1:
                steps.append(math.hypot(out["cx"][i] - out["cx"][i - 1], out["cy"][i] - out["cy"][i - 1]) * px)
        row["median_step_um"] = median(steps)
        row["max_step_um"] = max(steps) if steps else NAN
        row["median_radius_um"] = median(out["radius_px"]) * px
        yR = minmax(out["red"]); yG = minmax(out["green"])
        fitR = fit_arctan(out["t_s"], yR, -1, dt)
        fitG = fit_arctan(out["t_s"], yG, +1, dt)
        for tag, ft in (("rab5", fitR), ("rab7", fitG)):
            if ft is None:
                notes.append("%s fit failed or <6 frames" % tag)
                continue
            row["tau_%s_s" % tag] = ft["tau"]; row["t0_%s_s" % tag] = ft["t0"]; row["r2_%s" % tag] = ft["r2"]
            row["A_%s" % tag] = ft["A"]
        if fitR is not None and fitG is not None:
            row["lag_s"] = fitG["t0"] - fitR["t0"]
    else:
        notes.append("SACHET tracked no frame (seed not on a ring?)")
    if lost0 >= 0:
        notes.append("lost at crop frame %d" % lost0)
    row["notes"] = "; ".join(notes)
    return row, fitR, fitG, yR, yG


# ----------------------------------------------------------------------------------------------------------------
# plots
# ----------------------------------------------------------------------------------------------------------------
def _dash_line(plot, x, y0, y1, color):
    plot.setColor(color)
    plot.setLineWidth(1)
    plot.drawDottedLine(x, y0, x, y1, 3)


def trace_plot(title, out, yR, yG, fitR, fitG, width=640, height=360, extra=None, annotate=True):
    """ImageJ Plot of SACHET membrane Rab5/Rab7 (min-max normalised) with arctan fits.
    extra: optional list of (t, y, color, label) faint point series (e.g. detector traces)."""
    plot = Plot(title, "time (s)", "normalised intensity")
    plot.setSize(width, height)
    t = out["t_s"] if out else []
    xmin = min(t) if t else 0.0; xmax = max(t) if t else 1.0
    if extra:
        for (te, ye, ce, le) in extra:
            if te:
                xmin = min(xmin, min(te)); xmax = max(xmax, max(te))
    if xmax <= xmin:
        xmax = xmin + 1.0
    ytop = 1.45 if annotate else 1.15
    plot.setLimits(xmin - 0.02 * (xmax - xmin), xmax + 0.02 * (xmax - xmin), -0.15, ytop)
    if extra:
        for (te, ye, ce, le) in extra:
            if te:
                plot.setColor(ce); plot.setLineWidth(1)
                plot.addPoints(jarray(te, "d"), jarray(ye, "d"), Plot.LINE)
    labels = []
    if t:
        plot.setColor(COL_RAB5); plot.setLineWidth(2)
        plot.addPoints(jarray(t, "d"), jarray(yR, "d"), Plot.CIRCLE); labels.append("SACHET Rab5")
        plot.setColor(COL_RAB7); plot.setLineWidth(2)
        plot.addPoints(jarray(t, "d"), jarray(yG, "d"), Plot.BOX); labels.append("SACHET Rab7")
        tt = [min(t) + (max(t) - min(t)) * i / 200.0 for i in range(201)]
        for ft, sign, col in ((fitR, -1, COL_RAB5), (fitG, +1, COL_RAB7)):
            if ft is None:
                continue
            p = (ft["off"], ft["A"], ft["t0"], ft["tau"])
            plot.setColor(col); plot.setLineWidth(3)
            plot.addPoints(jarray(tt, "d"), jarray([atan_model(q, p, sign) for q in tt], "d"), Plot.LINE)
            _dash_line(plot, ft["t0"], -0.15, ytop, col)
    if labels and annotate:
        for k, (ft, col, nm) in enumerate(((fitR, COL_RAB5, "Rab5 (SACHET)"), (fitG, COL_RAB7, "Rab7 (SACHET)"))):
            if ft is None:
                txt = "%s: no fit" % nm
            else:
                txt = "%s: t0 %.0f s, tau %.0f s, R2 %.2f" % (nm, ft["t0"], ft["tau"], ft["r2"])
            plot.setColor(col)
            plot.addLabel(0.02, 0.07 + 0.07 * k, txt)
        if fitR is not None and fitG is not None:
            plot.setColor(Color.black)
            plot.addLabel(0.02, 0.21, "lag (Rab7 - Rab5 midpoint) %+.0f s" % (fitG["t0"] - fitR["t0"]))
    if extra and annotate:
        plot.setColor(Color.gray)
        plot.addLabel(0.62, 0.07, "faint lines: detector traces")
    plot.setColor(Color.black); plot.setLineWidth(1)
    return plot


def save_plot_png(plot, path):
    imp = plot.getImagePlus()
    IJ.saveAs(imp, "PNG", path)
    imp.close()


# ----------------------------------------------------------------------------------------------------------------
# the shared event loop (stage 2 pre-run, stage 5 detailed run)
# ----------------------------------------------------------------------------------------------------------------
def run_events(script_service, run_dir, seeds_csv, out_root, summary_name, mode, only_ids=None, overwrite=False,
               extra_dirs=None, log=None, prerun=False):
    """mode: 'unattended' | 'unattended_auto_reseed' | 'interactive'. Resumes: an event whose output folder already
    has params.txt is not re-run unless overwrite. Writes <out_root>/<event_id>/trace.png and <out_root>/<summary_name>
    after every event. Returns the summary rows."""
    def say(msg):
        IJ.log(msg)
        if log is not None:
            log.append(msg)
    js = find_js(extra_dirs)
    if not plugin_available():
        say("WARNING: the SACHET contour plugin (Demo_Plugins-0.1.0-SNAPSHOT.jar) is not on the class path")
    seeds = read_csv(seeds_csv)
    header = SUMMARY_COLS + (PRERUN_EXTRA if prerun else [])
    if not seeds:
        say("no events in %s - nothing to run (empty summary written)" % seeds_csv)
        ensure_dir(out_root)
        write_csv(os.path.join(out_root, summary_name), header, [])
        return []
    crop_dir = os.path.dirname(seeds_csv)
    ensure_dir(out_root)
    summary_path = os.path.join(out_root, summary_name)
    header = SUMMARY_COLS + (PRERUN_EXTRA if prerun else [])
    old = dict((r.get("event_id"), r) for r in read_csv(summary_path))
    rows = []
    t_all = time.time()
    for i, ev in enumerate(seeds):
        eid = ev.get("event_id", "")
        if only_ids and eid not in only_ids:
            if eid in old:
                rows.append(old[eid])
            continue
        od = os.path.join(out_root, eid)
        stack = ev.get("crop_file", "")
        if not os.path.isabs(stack):
            stack = os.path.join(crop_dir, stack)
        done = os.path.isfile(os.path.join(od, "params.txt"))
        runtime = NAN
        if overwrite or not done:
            if not os.path.isfile(stack):
                say("%s: crop file missing (%s) - skipped" % (eid, stack))
                continue
            say("[%d/%d] SACHET %s on %s" % (i + 1, len(seeds), mode, eid))
            try:
                runtime = run_sachet(script_service, js, stack, fnum(ev.get("seed_x")), fnum(ev.get("seed_y")),
                                     inum(ev.get("seed_frame"), 0), inum(ev.get("LINE_LENGTH"), 13),
                                     fnum(ev.get("PSF_SIGMA"), 1.5), inum(ev.get("NUM_ANGLES"), 20), od,
                                     interactive=(mode == "interactive"),
                                     auto_reseed=(mode == "unattended_auto_reseed"), event_id=eid)
            except Exception, e:
                say("%s: SACHET failed: %s" % (eid, e))
        else:
            runtime = fnum(read_params(os.path.join(od, "params.txt")).get("runtime_s"))
            say("[%d/%d] %s already done (resume) - re-summarising" % (i + 1, len(seeds), eid))
        dt = fnum(ev.get("frame_interval_s"), 1.0); px = fnum(ev.get("pixel_um"), 1.0)
        out = read_sachet_output(od, inum(ev.get("crop_f0"), 0), dt, px)
        row, fR, fG, yR, yG = summarise_event(ev, out, mode, runtime)
        rows.append(row)
        try:
            pl = trace_plot("%s  SACHET %s" % (eid, mode), out, yR, yG, fR, fG)
            save_plot_png(pl, os.path.join(od, "trace.png"))
        except Exception, e:
            say("%s: trace plot failed: %s" % (eid, e))
        write_csv(summary_path, header, rows + [old[k] for k in old if k not in [r["event_id"] for r in rows]
                                                and (not only_ids or k not in only_ids)])
    say("SACHET %s: %d events, %.1f s -> %s" % (mode, len(rows), time.time() - t_all, summary_path))
    return rows


if __name__ in ("__main__", "__builtin__"):
    try:
        _isfile = os.path.basename(__file__) == "sachet_run_lib.py"
    except NameError:
        _isfile = True
    if _isfile:
        IJ.log("sachet_run_lib.py is the shared library of the SACHET pipeline, not a command. "
               "Run SACHET_2_PreRun_SACHET, SACHET_3_Review_Candidates or SACHET_5_Detailed_SACHET instead.")
