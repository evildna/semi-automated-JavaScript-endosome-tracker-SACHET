#@ File (label="Run folder (output of SACHET_1 + SACHET_2)", style="directory") run_dir
#@ String (label="Reviewer (initials)", value="") reviewer
#@ Boolean (label="Render cards only (no review; works headless)", value=false) render_only
#@ Boolean (label="Render only: also re-render candidates already decided", value=true) include_decided
#@ Integer (label="Max frames per montage row", value=16, min=6, max=30) max_cols
"""SACHET_3_Review_Candidates.py -- stage 3 of the SACHET Fiji pipeline (version 1.0.0).

One-by-one review of the Rab5 -> Rab7 conversion candidates of stage 1, with the SACHET pre-run of stage 2 as the
primary evidence. For every candidate (sorted by score; candidates already in review/review_decisions.csv are skipped
= resume) ONE decision card is rendered (ColorProcessor) and shown in an image window:
  top-left   whole field at the middle frame (merge: Rab5 magenta, Rab7 green), crop box (yellow), detector track
             (yellow line), SACHET centroid path (cyan), scale bar
  top-right  identity, rule results, SACHET pre-run result, flags and the three questions
  middle     Rab5 row (grey), Rab7 row (grey), merge row; fixed contrast per channel across the card (1st-99.7th
             percentile of the shown window); SACHET contour = solid cyan; detector circle of the detected radius =
             dashed yellow (fainter) with a + at its centre; 'not detected' (detector) and 'SACHET lost' labels;
             the frames at the fitted Rab5 / Rab7 midpoints are framed in magenta / green (SACHET fits when available,
             otherwise the stage-1 fits); <= max_cols frames sampled evenly including the midpoint frames
  bottom     (a) SACHET membrane Rab5/Rab7 traces (min-max normalised) with arctan fits (bold) + detector traces
             (faint); (b) SACHET centroid step per frame (steps > half the median SACHET radius circled red) and
             (c) SACHET contour radius over time (detector radius faint)
A second window ('SACHET adjust') shows the analysis image at the seed frame with the crop box as a Rectangle ROI
(toggle to the seed PointRoi with the 'Toggle box / seed ROI' button); the user may move either.
A non-blocking dialog records Accept / Reject / Unsure, a comment, 'use adjusted box/seed/frames', and offers
Save & next / Back / Stop & save and 'Add missed event...' (point on the Adjust window + frame range -> a row with
decision 'added', id M001...). review_seconds is measured per card (accumulated when a card is revisited).
review/review_decisions.csv is rewritten after EVERY decision; review/cards/<candidate_id>.png is saved for every
card shown. Frames are shown 1-based in the card and dialogs (as on the ImageJ slider); files store 0-based frames.
render_only=True writes all cards (plus review/cards_index.csv) without any window (headless OK).

Headless card rendering (macOS example):
  fiji-macos-arm64 --heap 6g -Djava.awt.headless=true -Dsachet.dir=<SACHET scripts folder> \
     --run SACHET_3_Review_Candidates.py "run_dir='/path/run',reviewer='',render_only=true,include_decided=true,max_cols=16"
"""
import sys, os, math, time, json
sys.dont_write_bytecode = True
from java.lang import System
from java.awt import Color, Font, GraphicsEnvironment, Rectangle
from java.awt.event import ActionListener
from java.util import Arrays
from ij import IJ, ImagePlus, CompositeImage
from ij.process import ColorProcessor, FloatProcessor, ImageProcessor
from ij.gui import Roi, PointRoi, Overlay, PolygonRoi, Plot


def _find_lib():
    d = []
    if System.getProperty("sachet.dir"):
        d.append(System.getProperty("sachet.dir"))
    try:
        d.append(os.path.dirname(os.path.abspath(__file__)))
    except NameError:
        pass
    ij = IJ.getDirectory("imagej")
    if ij:
        d += [os.path.join(ij, "scripts", "Plugins", "SACHET"), os.path.join(ij, "jars", "Lib")]
    for x in d:
        if x and os.path.isfile(os.path.join(x, "sachet_run_lib.py")):
            if x not in sys.path:
                sys.path.insert(0, x)
            return x
    raise IOError("sachet_run_lib.py not found (install it in Fiji.app/scripts/Plugins/SACHET/)")


LIBDIR = _find_lib()
import sachet_run_lib as L
reload(L)

VERSION = "SACHET_3_Review_Candidates.py 1.0.1"
TAU, SQ, MU, BUL, DASH, SIG = u"\u03c4", u"\u00b2", u"\u00b5", u"\u2022", u"\u2013", u"\u03c3"
DEC_HEADER = ["candidate_id", "decision", "comment", "crop_x0", "crop_y0", "crop_w", "crop_h", "crop_f0", "crop_f1",
              "seed_x", "seed_y", "seed_frame", "reviewer", "timestamp_iso", "review_seconds"]
CYAN = Color(0, 230, 255)
YEL_FAINT = Color(200, 190, 60)
YEL = Color(255, 230, 0)
ORANGE = Color(255, 150, 0)
MAG = Color(230, 0, 230)
GRN = Color(40, 220, 60)
FAINT_R5 = Color(0xe8, 0xa5, 0xd3)
FAINT_R7 = Color(0xa6, 0xd9, 0xae)
TILE = 84
GAP = 4
FONT = Font("SansSerif", Font.PLAIN, 12)
FONT_B = Font("SansSerif", Font.BOLD, 13)
FONT_S = Font("SansSerif", Font.PLAIN, 10)
MONO = Font("Monospaced", Font.PLAIN, 13)
NAN = float("nan")
RUN = run_dir.getAbsolutePath()
REVIEW = L.ensure_dir(os.path.join(RUN, "review"))
CARDS = L.ensure_dir(os.path.join(REVIEW, "cards"))
DEC_PATH = os.path.join(REVIEW, "review_decisions.csv")


def isnan(x):
    return x != x


def f1(x, fmt="%.0f", nan=DASH):
    return nan if (x is None or isnan(x)) else (fmt % x)


# ================================================================================================ data loading
def load_run():
    imp = IJ.openImage(os.path.join(RUN, "analysis_image.tif"))
    if imp is None:
        raise IOError("cannot open analysis_image.tif in " + RUN)
    if imp.getNFrames() == 1 and imp.getNSlices() > 1:
        imp.setDimensions(imp.getNChannels(), 1, imp.getNSlices())
    log = {}
    p = os.path.join(RUN, "run_log.json")
    if os.path.isfile(p):
        try:
            log = json.load(open(p))
        except Exception:
            log = {}
    cal = imp.getCalibration()
    px = cal.pixelWidth if (cal.scaled() and cal.pixelWidth > 0) else NAN
    for k in ("analysis_pixel_um", "analysis_pixel_size_um", "pixel_um"):
        if isnan(px) and k in log:
            px = float(log[k])
    dt = cal.frameInterval if cal.frameInterval > 0 else NAN
    if isnan(dt):
        dt = float(log.get("frame_interval_s", 1.0))
    preset = log.get("preset_name", "")
    if not preset:
        preset = log.get("preset", "")
        if isinstance(preset, dict):
            preset = preset.get("name", "")
    src = log.get("input_path", log.get("input", ""))
    cands = L.read_csv(os.path.join(RUN, "candidates.csv"))
    cands.sort(key=lambda r: -L.fnum(r.get("score"), -1e9))
    need = set([r.get("track_id") for r in cands])
    tracks = {}
    for r in L.read_csv(os.path.join(RUN, "tracks.csv")):
        if r.get("track_id") in need:
            tracks.setdefault(r["track_id"], []).append(dict(frame=L.inum(r["frame"]), x=L.fnum(r["x"]), y=L.fnum(r["y"]),
                                                             rad=L.fnum(r["radius_px"]), Rn=L.fnum(r["R_net"]),
                                                             Gn=L.fnum(r["G_net"])))
    for k in tracks:
        tracks[k].sort(key=lambda q: q["frame"])
    pre = dict((r.get("event_id"), r) for r in L.read_csv(os.path.join(RUN, "sachet_prerun", "prerun_summary.csv")))
    pseeds = dict((r.get("event_id"), r) for r in L.read_csv(os.path.join(RUN, "prerun_crops", "seeds.csv")))
    return dict(imp=imp, px=px, dt=dt, preset=preset, src=src, log=log, cands=cands, tracks=tracks, pre=pre,
                pseeds=pseeds, T=imp.getNFrames(), W=imp.getWidth(), H=imp.getHeight())


def prerun_for(D, cid):
    """SACHET pre-run of one candidate in ANALYSIS coordinates, or None."""
    od = os.path.join(RUN, "sachet_prerun", cid)
    s = D["pseeds"].get(cid)
    if s is None or not os.path.isfile(os.path.join(od, "params.txt")):
        return None
    f0 = L.inum(s.get("crop_f0"), 0); x0 = L.fnum(s.get("crop_x0"), 0.0); y0 = L.fnum(s.get("crop_y0"), 0.0)
    out = L.read_sachet_output(od, f0, D["dt"], D["px"])
    out["x0"], out["y0"], out["f0"] = x0, y0, f0
    out["summary"] = D["pre"].get(cid, {})
    out["seed_frame_rec"] = f0 + L.inum(s.get("seed_frame"), 0)
    # contours keyed by ANALYSIS frame, in ANALYSIS coordinates
    cont = {}
    for fr1, pts in out.get("contours", {}).items():
        cont[f0 + fr1 - 1] = [(px_ + x0, py_ + y0) for px_, py_ in pts]
    out["cont_rec"] = cont
    out["cx_rec"] = [v + x0 for v in out["cx"]]
    out["cy_rec"] = [v + y0 for v in out["cy"]]
    return out


def plane(imp, c, f):
    st = imp.getStack()
    return st.getProcessor(imp.getStackIndex(c + 1, 1, f + 1)).convertToFloatProcessor()


def percentiles(arrs, lo=1.0, hi=99.7):
    n = sum([len(a) for a in arrs])
    if n == 0:
        return 0.0, 1.0
    allp = Arrays.copyOf(arrs[0], n)
    pos = len(arrs[0])
    for a in arrs[1:]:
        System.arraycopy(a, 0, allp, pos, len(a)); pos += len(a)
    Arrays.sort(allp)
    a = allp[int(min(n - 1, max(0, round(lo / 100.0 * (n - 1)))))]
    b = allp[int(min(n - 1, max(0, round(hi / 100.0 * (n - 1)))))]
    return float(a), float(b if b > a else a + 1.0)


def to_byte(fp, lo, hi):
    g = fp.duplicate()
    g.subtract(lo)
    g.multiply(255.0 / (hi - lo))
    return g.convertToByteProcessor(False)


def gray_tile(fp, lo, hi, w, h):
    bp = to_byte(fp, lo, hi)
    bp.setInterpolationMethod(ImageProcessor.NONE)
    return bp.resize(w, h).convertToColorProcessor()


def merge_tile(fr, fg, rl, rh, gl, gh, w, h, interp=ImageProcessor.NONE):
    br = to_byte(fr, rl, rh); bg = to_byte(fg, gl, gh)
    cp = ColorProcessor(fr.getWidth(), fr.getHeight())
    cp.setRGB(br.getPixels(), bg.getPixels(), br.getPixels())
    cp.setInterpolationMethod(interp)
    return cp.resize(w, h)


def crop_fp(fp, x0, y0, w, h):
    fp.setRoi(Rectangle(int(x0), int(y0), int(w), int(h)))
    return fp.crop()


# ================================================================================================ drawing helpers
def text(ip, s, x, y, color=Color.black, font=FONT):
    ip.setFont(font); ip.setColor(color); ip.setAntialiasedText(True)
    ip.drawString(s, int(x), int(y))


def dashed_circle(ip, cx, cy, r, color, n=24):
    ip.setColor(color); ip.setLineWidth(1)
    for k in range(n):
        if k % 2:
            continue
        a1 = 2 * math.pi * k / n; a2 = 2 * math.pi * (k + 1) / n
        ip.drawLine(int(round(cx + r * math.cos(a1))), int(round(cy + r * math.sin(a1))),
                    int(round(cx + r * math.cos(a2))), int(round(cy + r * math.sin(a2))))


def cross(ip, x, y, color, s=4):
    ip.setColor(color); ip.setLineWidth(1)
    ip.drawLine(int(x - s), int(y), int(x + s), int(y)); ip.drawLine(int(x), int(y - s), int(x), int(y + s))


def polyline(ip, pts, color, width=1, closed=False):
    if len(pts) < 2:
        return
    ip.setColor(color); ip.setLineWidth(width)
    q = pts + ([pts[0]] if closed else [])
    for (xa, ya), (xb, yb) in zip(q[:-1], q[1:]):
        if isnan(xa) or isnan(xb):
            continue
        ip.drawLine(int(round(xa)), int(round(ya)), int(round(xb)), int(round(yb)))
    ip.setLineWidth(1)


def frame_box(ip, x, y, w, h, color, width=3):
    ip.setColor(color)
    for k in range(width):
        ip.drawRect(x - 1 - k, y - 1 - k, w + 2 + 2 * k, h + 2 + 2 * k)


def plot_ip(plot):
    return plot.getImagePlus().getProcessor().convertToColorProcessor()


# ================================================================================================ the card
def pick_frames(first, last, marks, maxcols):
    fr = list(range(first, last + 1))
    if len(fr) <= maxcols:
        return fr
    n = maxcols - 2
    idx = set([int(round(i * (len(fr) - 1) / float(n - 1))) for i in range(n)])
    for m in marks:
        if m is not None and first <= m <= last:
            idx.add(m - first)
    return [fr[i] for i in sorted(idx)]


def explain_flags(c, pre, D):
    out = []
    dt0 = L.fnum(c.get("dt0_s"))
    for f in [q.strip() for q in (c.get("flags") or "").split(";") if q.strip()]:
        if f == "STEP-LIKE":
            out.append("STEP-LIKE: a fitted transition is a step (%s at its bound) - check for an identity switch" % TAU)
        elif f == "JUMP-AT-MIDPOINT":
            out.append("JUMP-AT-MIDPOINT: centroid jump at a midpoint - possibly a different endosome")
        elif f == "RAB7-BEFORE-RAB5":
            out.append("RAB7-BEFORE-RAB5: Rab7 midpoint before the Rab5 midpoint (%s s) - atypical" % f1(dt0, "%+.0f"))
        elif f == "PARTIAL":
            out.append("PARTIAL: the transition starts or ends outside the recording")
        elif f == "PUNCTUM":
            lg = D.get("log", {}) or {}
            rsf = (lg.get("rules", {}) or {}).get("RING_SIGMA_FACTOR", 3.0)
            what = "ring radius" if lg.get("detection_mode") == "ring" else "detected radius"
            out.append("PUNCTUM: %s < %g %s_PSF - probably not a resolvable ring" % (what, rsf, SIG))
        else:
            out.append(f)
    if pre is None:
        out.append("NO SACHET PRE-RUN for this candidate - detector-only card (run SACHET_2_PreRun_SACHET)")
    else:
        tf = L.fnum(pre["summary"].get("tracked_fraction"))
        if isnan(tf) or tf < 0.8:
            out.append("SACHET pre-run failed: tracked %s of the frames after the seed (< 80 %%)" % f1(100 * tf if not isnan(tf) else tf, "%.0f %%"))
    return out


def render_card(D, c, maxcols, index=None, n_total=None, override=None):
    """Returns (ColorProcessor, info dict). override: dict with crop/seed values to draw instead of the candidate's."""
    imp, px, dt = D["imp"], D["px"], D["dt"]
    cid = c["candidate_id"]
    v = dict(c)
    if override:
        v.update(override)
    x0, y0, cw, ch = L.inum(v["crop_x0"]), L.inum(v["crop_y0"]), L.inum(v["crop_w"]), L.inum(v["crop_h"])
    cf0, cf1 = L.inum(v["crop_f0"]), L.inum(v["crop_f1"])
    cw = max(1, min(cw, D["W"] - x0)); ch = max(1, min(ch, D["H"] - y0))
    tr = D["tracks"].get(c.get("track_id"), [])
    tbf = dict((q["frame"], q) for q in tr)
    pre = prerun_for(D, cid)
    has_pre = pre is not None and pre["n"] > 0
    tfirst = L.inum(c.get("frame_first"), cf0); tlast = L.inum(c.get("frame_last"), cf1)
    first = max(tfirst - 2, cf0, 0); last = min(tlast + 2, cf1, D["T"] - 1)
    if has_pre:
        first = min(first, max(min(pre["frame_rec"]), cf0)); last = max(last, min(max(pre["frame_rec"]), cf1))
    # fits: SACHET first, stage-1 fits as fall-back for the midpoint frames
    fitR = fitG = None; yR = yG = []
    if has_pre:
        yR = L.minmax(pre["red"]); yG = L.minmax(pre["green"])
        fitR = L.fit_arctan(pre["t_s"], yR, -1, dt); fitG = L.fit_arctan(pre["t_s"], yG, +1, dt)
    det_t = [q["frame"] * dt for q in tr]
    det_R = L.minmax([q["Rn"] for q in tr]); det_G = L.minmax([q["Gn"] for q in tr])
    dfitR = dfitG = None
    if not has_pre:
        dfitR = L.fit_arctan(det_t, det_R, -1, dt); dfitG = L.fit_arctan(det_t, det_G, +1, dt)
    src_fit = "SACHET" if (fitR is not None or fitG is not None) else "detector"
    t0R = fitR["t0"] if fitR else (dfitR["t0"] if dfitR else L.fnum(c.get("t0_rab5_s")))
    t0G = fitG["t0"] if fitG else (dfitG["t0"] if dfitG else L.fnum(c.get("t0_rab7_s")))
    def midframe(t0):   # only frame a midpoint that lies inside the shown window
        if isnan(t0) or t0 < (first - 0.5) * dt or t0 > (last + 0.5) * dt:
            return None
        return int(min(max(round(t0 / dt), first), last))
    mR = midframe(t0R); mG = midframe(t0G)
    frames = pick_frames(first, last, [mR, mG], maxcols)
    n = len(frames)
    # contrast per channel over the shown window
    tiles = {}
    arrR = []; arrG = []
    for f in range(first, last + 1):
        a = crop_fp(plane(imp, 0, f), x0, y0, cw, ch); b = crop_fp(plane(imp, 1, f), x0, y0, cw, ch)
        tiles[f] = (a, b); arrR.append(a.getPixels()); arrG.append(b.getPixels())
    rl, rh = percentiles(arrR); gl, gh = percentiles(arrG)
    s = TILE / float(max(cw, ch)); tw = int(round(cw * s)); th = int(round(ch * s))
    # ---- plots
    extra = [(det_t, det_R, FAINT_R5, "detector Rab5"), (det_t, det_G, FAINT_R7, "detector Rab7")]
    if has_pre:
        ptr = L.trace_plot("traces", pre, yR, yG, fitR, fitG, 560, 240, extra=extra, annotate=False)
    else:
        fake = dict(t_s=det_t)
        ptr = L.trace_plot("traces", fake, det_R, det_G, dfitR, dfitG, 560, 240, extra=None, annotate=False)
    ip_tr = plot_ip(ptr)
    ip_st, ip_rd, big_steps, med_rad_um = identity_plots(D, tr, pre if has_pre else None, t0R, t0G)
    # ---- canvas geometry
    left = 64
    montage_w = left + n * (tw + GAP) + 20
    plots_w = ip_tr.getWidth() + max(ip_st.getWidth(), ip_rd.getWidth()) + 60
    Wc = max(1480, montage_w, plots_w)
    ctx = 380
    top_h = ctx + 58
    mont_y = top_h + 34
    mont_h = 3 * (th + GAP)
    plots_y = mont_y + mont_h + 40
    Hc = plots_y + max(ip_tr.getHeight(), ip_st.getHeight() + ip_rd.getHeight() + 22) + 30
    cp = ColorProcessor(Wc, Hc)
    cp.setColor(Color.white); cp.fill()
    # ---- context
    mid = int(min(max((first + last) // 2, 0), D["T"] - 1))
    FR = plane(imp, 0, mid); FG = plane(imp, 1, mid)
    frl, frh = percentiles([FR.getPixels()]); fgl, fgh = percentiles([FG.getPixels()])
    sc = ctx / float(max(D["W"], D["H"]))
    cwid = int(round(D["W"] * sc)); chei = int(round(D["H"] * sc))
    interp = ImageProcessor.NONE if sc >= 1.5 else ImageProcessor.BILINEAR
    cimg = merge_tile(FR, FG, frl, frh, fgl, fgh, cwid, chei, interp)
    ox, oy = 20, 42
    cp.insert(cimg, ox, oy)
    text(cp, "where it is: frame %d (%s s)" % (mid + 1, f1(mid * dt)), ox, 16, font=FONT_B)
    text(cp, "yellow box = crop, yellow line = detector track, cyan = SACHET path", ox, 34, Color.darkGray, FONT_S)
    cp.setColor(YEL); cp.setLineWidth(2)
    cp.drawRect(int(ox + x0 * sc), int(oy + y0 * sc), int(round(cw * sc)), int(round(ch * sc)))
    cp.setLineWidth(1)
    polyline(cp, [(ox + (q["x"] + 0.5) * sc, oy + (q["y"] + 0.5) * sc) for q in tr], YEL, 1)
    if has_pre:
        polyline(cp, [(ox + (a + 0.5) * sc, oy + (b + 0.5) * sc) for a, b in zip(pre["cx_rec"], pre["cy_rec"])], CYAN, 1)
    for bar_um in (5.0, 2.0, 1.0, 0.5):
        bl = bar_um / px * sc
        if bl <= 0.45 * cwid:
            break
    cp.setColor(Color.white); cp.setLineWidth(4)
    cp.drawLine(int(ox + 0.05 * cwid), int(oy + 0.95 * chei), int(ox + 0.05 * cwid + bl), int(oy + 0.95 * chei))
    cp.setLineWidth(1)
    text(cp, "%g %sm" % (bar_um, MU), ox + 0.05 * cwid, oy + 0.95 * chei - 6, Color.white, FONT)
    # ---- info block
    ix = ox + max(cwid, 380) + 40; iy = 20
    lines = []
    head = "%s" % cid + ("   (candidate %d of %d, sorted by score)" % (index + 1, n_total) if index is not None else "")
    lines.append((head, FONT_B, Color.black))
    lines.append(("", MONO, Color.black))
    srcname = os.path.basename(D["src"]) if D["src"] else os.path.basename(RUN)
    lines.append(("file        : %s  (preset %s, %.1f nm/px, %s s/frame)" % (srcname, D["preset"] or "?", px * 1000, f1(dt, "%.2f")), MONO, Color.black))
    lines.append(("track       : %s, frames %d%s%d, %s detections; crop frames %d%s%d"
                  % (c.get("track_id"), tfirst + 1, DASH, tlast + 1, c.get("n_detections", "?"), cf0 + 1, DASH, cf1 + 1), MONO, Color.black))
    rad_det = L.fnum(c.get("radius_px"))
    lines.append(("radius      : detector %s nm (median); SACHET contour %s nm" %
                  (f1(rad_det * px * 1000), f1(med_rad_um * 1000)), MONO, Color.black))
    lines.append(("stage-1     : score %s; R%s Rab5 %s, Rab7 %s; midpoints %s / %s s; lag %s s" %
                  (f1(L.fnum(c.get("score")), "%.2f"), SQ, f1(L.fnum(c.get("r2_rab5")), "%.2f"),
                   f1(L.fnum(c.get("r2_rab7")), "%.2f"), f1(L.fnum(c.get("t0_rab5_s"))), f1(L.fnum(c.get("t0_rab7_s"))),
                   f1(L.fnum(c.get("dt0_s")), "%+.0f")), MONO, Color.black))
    if pre is not None:
        smy = pre["summary"]
        lost = L.inum(smy.get("lost_at_frame"), -1)
        avail = L.inum(smy.get("crop_frames"), 0) - L.inum(smy.get("seed_frame"), 0)
        lines.append(("SACHET pre-run: tracked %d/%d frames%s" % (pre["n"], avail, (" (lost at frame %d)" % (lost + 1)) if lost >= 0 else " (never lost)"), MONO, Color(0, 110, 140)))
        lag = (fitG["t0"] - fitR["t0"]) if (fitR and fitG) else NAN
        lines.append(("                %s Rab5 %s s, %s Rab7 %s s, lag %s s, R%s %s / %s" %
                      (TAU, f1(fitR["tau"] if fitR else NAN), TAU, f1(fitG["tau"] if fitG else NAN), f1(lag, "%+.0f"),
                       SQ, f1(fitR["r2"] if fitR else NAN, "%.2f"), f1(fitG["r2"] if fitG else NAN, "%.2f")), MONO, Color(0, 110, 140)))
    else:
        lines.append(("SACHET pre-run: none (detector-only card)", MONO, Color(160, 60, 0)))
    lines.append(("", MONO, Color.black))
    fl = explain_flags(c, pre, D)
    if has_pre:
        shared = 0; off = 0
        for fr_, xa, ya in zip(pre["frame_rec"], pre["cx_rec"], pre["cy_rec"]):
            q = tbf.get(fr_)
            if q is None or isnan(xa):
                continue
            shared += 1
            if math.hypot(xa - q["x"], ya - q["y"]) > max(q["rad"], 2.0):
                off += 1
        if shared and off > 0.2 * shared:
            fl.append("SACHET DRIFT: centre > 1 detector radius from the detector in %d/%d shared frames" % (off, shared))
        for nm_, ft_ in (("Rab5", fitR), ("Rab7", fitG)):
            if ft_ is None or ft_["r2"] < 0.5:
                fl.append("SACHET %s trace: no clean transition (R%s %s < 0.5)" % (nm_, SQ, f1(ft_["r2"] if ft_ else NAN, "%.2f")))
            elif ft_["t0"] < (first - 0.5) * dt or ft_["t0"] > (last + 0.5) * dt:
                fl.append("SACHET %s midpoint %s s lies outside the shown frames" % (nm_, f1(ft_["t0"])))
    if fl:
        lines.append(("FLAGS:", MONO, Color(180, 0, 0)))
        for q in fl:
            words = q.split(" "); cur = ""; first_line = True
            for w_ in words:
                if len(cur) + len(w_) + 1 > 100:
                    lines.append((("  %s " % BUL if first_line else "    ") + cur, MONO, Color(180, 0, 0)))
                    cur = w_; first_line = False
                else:
                    cur = (cur + " " + w_) if cur else w_
            lines.append((("  %s " % BUL if first_line else "    ") + cur, MONO, Color(180, 0, 0)))
        lines.append(("", MONO, Color.black))
    for q in ["DECIDE:",
              "  1. SAME endosome in every frame? (no jump to a neighbour; panel b)",
              "  2. On that endosome, does Rab5 fall AND Rab7 rise? (rows + panel a)",
              "  3. RING with a hollow lumen (SACHET-suitable) or a punctum?",
              "  Accept = yes to 1 and 2. Write 'punctum' in the comment if 3 is no."]:
        lines.append((q, MONO, Color.black))
    yy = iy
    for s_, fnt, col in lines:
        text(cp, s_, ix, yy, col, fnt); yy += 17
    # ---- montage
    labels = ["Rab5", "Rab7", "merge"]
    for row in range(3):
        text(cp, labels[row], 10, mont_y + row * (th + GAP) + th // 2 + 5, Color.black, FONT_B)
    last_tracked = max(pre["frame_rec"]) if has_pre else -1
    tracked = set(pre["frame_rec"]) if has_pre else set()
    seed_rec = pre["seed_frame_rec"] if pre is not None else L.inum(c.get("seed_frame"), cf0)
    lost_rec = L.inum(pre["summary"].get("lost_at_frame"), -1) if pre is not None else -1
    for j, f in enumerate(frames):
        xx = left + j * (tw + GAP)
        text(cp, "%s s" % f1(f * dt), xx + 2, mont_y - 18, Color.black, FONT_S)
        text(cp, "fr %d" % (f + 1), xx + 2, mont_y - 6, Color.black, FONT_S)
        a, b = tiles[f]
        imgs = [gray_tile(a, rl, rh, tw, th), gray_tile(b, gl, gh, tw, th), merge_tile(a, b, rl, rh, gl, gh, tw, th)]
        for row in range(3):
            yy = mont_y + row * (th + GAP)
            t_ = imgs[row]
            det = tbf.get(f)
            if det is not None:
                cx = (det["x"] - x0 + 0.5) * s; cy = (det["y"] - y0 + 0.5) * s
                dashed_circle(t_, cx, cy, max(det["rad"], 0.5) * s, YEL_FAINT)
                cross(t_, cx, cy, YEL_FAINT, 3)
            if has_pre and f in pre["cont_rec"]:
                pts = [((xp - x0 + 0.5) * s, (yp - y0 + 0.5) * s) for xp, yp in pre["cont_rec"][f]]
                polyline(t_, pts, CYAN, 2, closed=True)
            cp.insert(t_, xx, yy)
            if det is None:
                text(cp, "not detected", xx + 3, yy + th - 4, ORANGE, FONT_S)
            if pre is not None and f >= seed_rec and f not in tracked:
                lab = "SACHET lost" if (lost_rec >= 0 and f >= lost_rec and (f > last_tracked or last_tracked < 0)) else "SACHET skipped"
                text(cp, lab, xx + 3, yy + 12, CYAN, FONT_S)
            hits = [col for mm, col in ((mR, MAG), (mG, GRN)) if mm is not None and f == mm]
            for k, col in enumerate(hits):
                frame_box(cp, xx - 3 * k, yy - 3 * k, tw + 6 * k, th + 6 * k, col, 3)
    text(cp, "cyan = SACHET contour (pre-run); dashed yellow = detector radius, + = its centre; magenta / green frame = "
         "fitted Rab5 / Rab7 midpoint (%s fits)" % src_fit, left, mont_y + mont_h + 14, Color.darkGray, FONT)
    # ---- plots
    lag_txt = ""
    if not isnan(t0R) and not isnan(t0G):
        lag_txt = "; Rab7 %s Rab5 midpoint %+.0f s" % (DASH, t0G - t0R)
    text(cp, "(a) Rab5 should fall, Rab7 should rise%s" % lag_txt, 30, plots_y - 6, Color.black, FONT_B)
    cp.insert(ip_tr, 20, plots_y)
    legend = ("bold: SACHET membrane trace + arctan fit;  faint: detector trace" if has_pre
              else "detector traces + arctan fits (no SACHET pre-run)")
    text(cp, legend, 30, plots_y + ip_tr.getHeight() + 14, Color.darkGray, FONT_S)
    rx = 20 + ip_tr.getWidth() + 40
    what = "SACHET" if has_pre else "detector"
    text(cp, "(b) identity: %s centroid step per frame (red circle = step > half the median radius)" % what, rx + 10, plots_y - 6, Color.black, FONT_B)
    cp.insert(ip_st, rx, plots_y)
    text(cp, "(c) %s contour radius over time (faint: detector radius); a jump plus a size change at a midpoint = "
         "likely a different endosome" % what, rx + 10, plots_y + ip_st.getHeight() + 16, Color.black, FONT)
    cp.insert(ip_rd, rx, plots_y + ip_st.getHeight() + 22)
    text(cp, "%s  |  %s" % (VERSION, time.strftime("%Y-%m-%d %H:%M")), Wc - 330, Hc - 8, Color.gray, FONT_S)
    info = dict(frames_shown=n, t0_rab5_s=t0R, t0_rab7_s=t0G, fit_source=src_fit, n_big_steps=big_steps,
                card_flags=" | ".join(fl),
                sachet_frames=(pre["n"] if pre is not None else -1),
                sachet_tracked_fraction=(L.fnum(pre["summary"].get("tracked_fraction")) if pre is not None else NAN))
    return cp, info


def identity_plots(D, tr, pre, t0R, t0G):
    px, dt = D["px"], D["dt"]
    if pre is not None:
        t = pre["t_s"]; xs = pre["cx_rec"]; ys = pre["cy_rec"]; rad = [r_ * px for r_ in pre["radius_px"]]
        fr = pre["frame_rec"]
    else:
        t = [q["frame"] * dt for q in tr]; xs = [q["x"] for q in tr]; ys = [q["y"] for q in tr]
        rad = [q["rad"] * px for q in tr]; fr = [q["frame"] for q in tr]
    st_t = []; st = []
    for i in range(1, len(t)):
        if fr[i] - fr[i - 1] == 1:
            st_t.append(t[i]); st.append(math.hypot(xs[i] - xs[i - 1], ys[i] - ys[i - 1]) * px)
    medr = L.median(rad)
    thr = 0.5 * medr if not isnan(medr) else NAN
    tall = t + [q["frame"] * dt for q in tr]
    xmin = min(tall) if tall else 0.0; xmax = max(tall) if tall else 1.0
    if xmax <= xmin:
        xmax = xmin + dt
    pad = 0.02 * (xmax - xmin)
    from jarray import array as ja
    p1 = Plot("step", "time (s)", "step (" + MU + "m)")
    p1.setSize(560, 110)
    ymax = max(st + [thr if not isnan(thr) else 0.1, 0.1]) * 1.15
    p1.setLimits(xmin - pad, xmax + pad, 0, ymax)
    big = 0
    if st:
        p1.setColor(Color.black); p1.setLineWidth(1)
        p1.addPoints(ja(st_t, "d"), ja(st, "d"), Plot.CONNECTED_CIRCLES)
        bt = [a for a, b in zip(st_t, st) if not isnan(thr) and b > thr]
        bs = [b for b in st if not isnan(thr) and b > thr]
        big = len(bs)
        if bs:
            p1.setColor(Color.red); p1.setLineWidth(2)
            p1.addPoints(ja(bt, "d"), ja(bs, "d"), Plot.CIRCLE)
    if not isnan(thr):
        p1.setColor(Color.gray); p1.setLineWidth(1); p1.drawDottedLine(xmin - pad, thr, xmax + pad, thr, 3)
    for tv, col in ((t0R, L.COL_RAB5), (t0G, L.COL_RAB7)):
        if not isnan(tv):
            p1.setColor(col); p1.drawDottedLine(tv, 0, tv, ymax, 3)
    p2 = Plot("radius", "time (s)", "radius (" + MU + "m)")
    p2.setSize(560, 110)
    drad = [q["rad"] * px for q in tr]
    allr = [r_ for r_ in rad + drad if not isnan(r_)]
    p2.setLimits(xmin - pad, xmax + pad, 0, (max(allr) * 1.15) if allr else 1.0)
    if pre is not None and drad:
        p2.setColor(Color(150, 180, 230)); p2.setLineWidth(1)
        p2.addPoints(ja([q["frame"] * dt for q in tr], "d"), ja(drad, "d"), Plot.LINE)
    if rad:
        p2.setColor(Color(31, 119, 180)); p2.setLineWidth(2)
        p2.addPoints(ja(t, "d"), ja(rad, "d"), Plot.CONNECTED_CIRCLES)
    for tv, col in ((t0R, L.COL_RAB5), (t0G, L.COL_RAB7)):
        if not isnan(tv):
            p2.setColor(col); p2.setLineWidth(1); p2.drawDottedLine(tv, 0, tv, (max(allr) * 1.15) if allr else 1.0, 3)
    return plot_ip(p1), plot_ip(p2), big, medr


def save_card(cp, cid):
    path = os.path.join(CARDS, "%s.png" % cid)
    IJ.saveAs(ImagePlus(cid, cp), "PNG", path)
    return path


# ================================================================================================ decisions I/O
def load_decisions():
    rows = L.read_csv(DEC_PATH)
    return dict((r["candidate_id"], r) for r in rows if r.get("candidate_id"))


def write_decisions(D, dec):
    order = [c["candidate_id"] for c in D["cands"]]
    rows = [dec[k] for k in order if k in dec] + [dec[k] for k in sorted(dec.keys()) if k not in order]
    L.write_csv(DEC_PATH, DEC_HEADER, rows)


def base_values(c, prev):
    src = prev if prev else c
    return dict((k, src.get(k, c.get(k))) for k in ("crop_x0", "crop_y0", "crop_w", "crop_h", "crop_f0", "crop_f1",
                                                     "seed_x", "seed_y", "seed_frame"))


# ================================================================================================ render only
def render_all(D):
    dec = load_decisions()
    rows = []
    t_all = time.time()
    n = len(D["cands"])
    for i, c in enumerate(D["cands"]):
        cid = c["candidate_id"]
        if cid in dec and not include_decided:
            continue
        t0 = time.time()
        cp, info = render_card(D, c, max_cols, i, n)
        path = save_card(cp, cid)
        info.update(candidate_id=cid, card=os.path.relpath(path, RUN), render_s=time.time() - t0, flags=c.get("flags", ""))
        rows.append(info)
        IJ.log("card %d/%d %s  (%.1f s)" % (i + 1, n, cid, time.time() - t0))
    L.write_csv(os.path.join(REVIEW, "cards_index.csv"),
                ["candidate_id", "card", "flags", "frames_shown", "fit_source", "t0_rab5_s", "t0_rab7_s", "n_big_steps",
                 "sachet_frames", "sachet_tracked_fraction", "render_s", "card_flags"], rows)
    IJ.log("rendered %d cards in %.1f s -> %s" % (len(rows), time.time() - t_all, CARDS))
    L.add_run_log_key(RUN, "stage3_review_cards", dict(script=VERSION, date=time.strftime("%Y-%m-%dT%H:%M:%S"),
                                                       n_cards=len(rows), runtime_s=time.time() - t_all))


# ================================================================================================ interactive review
class Adjust(object):
    """The 'SACHET adjust' window: analysis image with the crop box (Rectangle ROI) and the seed (PointRoi)."""

    def __init__(self, D):
        self.D = D
        imp = D["imp"]
        if imp.getNChannels() > 1 and not imp.isComposite():
            imp = CompositeImage(imp, IJ.COMPOSITE)
        self.imp = imp
        self.imp.setTitle("SACHET adjust - move the box (or toggle to the seed point)")
        try:
            self.imp.setC(1); IJ.run(self.imp, "Magenta", ""); self.imp.setC(2); IJ.run(self.imp, "Green", "")
            self.imp.setC(1)
        except Exception:
            pass
        self.imp.show()
        self.mode = "box"
        self.v = None

    def set(self, v, track=None):
        self.v = dict(v)
        self.track = track or []
        self.mode = "box"
        self.imp.setT(min(max(L.inum(v["seed_frame"]) + 1, 1), self.imp.getNFrames()))
        self.imp.setRoi(Roi(L.inum(v["crop_x0"]), L.inum(v["crop_y0"]), L.inum(v["crop_w"]), L.inum(v["crop_h"])))
        self.redraw()

    def redraw(self):
        ov = Overlay()
        v = self.v
        r = Roi(L.inum(v["crop_x0"]), L.inum(v["crop_y0"]), L.inum(v["crop_w"]), L.inum(v["crop_h"]))
        r.setStrokeColor(YEL); ov.add(r)
        p = PointRoi(L.fnum(v["seed_x"]) + 0.5, L.fnum(v["seed_y"]) + 0.5)
        p.setStrokeColor(CYAN); ov.add(p)
        if len(self.track) > 1:
            from jarray import array as ja
            pl = PolygonRoi(ja([q["x"] + 0.5 for q in self.track], "f"), ja([q["y"] + 0.5 for q in self.track], "f"),
                            Roi.POLYLINE)
            pl.setStrokeColor(Color(255, 255, 0, 140)); ov.add(pl)
        self.imp.setOverlay(ov)

    def capture(self):
        """Read the current ROI into self.v (box or seed, depending on the mode)."""
        roi = self.imp.getRoi()
        if roi is None:
            return
        if isinstance(roi, PointRoi):
            fp = roi.getFloatPolygon()
            nx, ny = fp.xpoints[0] - 0.5, fp.ypoints[0] - 0.5
            if abs(nx - L.fnum(self.v["seed_x"])) > 0.3 or abs(ny - L.fnum(self.v["seed_y"])) > 0.3 \
                    or self.imp.getT() - 1 != L.inum(self.v["seed_frame"]):
                self.v["seed_x"], self.v["seed_y"] = round(nx, 3), round(ny, 3)
                self.v["seed_frame"] = self.imp.getT() - 1
        elif roi.getType() == Roi.RECTANGLE:
            b = roi.getBounds()
            self.v["crop_x0"], self.v["crop_y0"], self.v["crop_w"], self.v["crop_h"] = b.x, b.y, b.width, b.height

    def toggle(self):
        self.capture()
        if self.mode == "box":
            self.mode = "seed"
            self.imp.setT(min(max(L.inum(self.v["seed_frame"]) + 1, 1), self.imp.getNFrames()))
            self.imp.setRoi(PointRoi(L.fnum(self.v["seed_x"]) + 0.5, L.fnum(self.v["seed_y"]) + 0.5))
            IJ.setTool("point")
        else:
            self.mode = "box"
            self.imp.setRoi(Roi(L.inum(self.v["crop_x0"]), L.inum(self.v["crop_y0"]), L.inum(self.v["crop_w"]),
                                L.inum(self.v["crop_h"])))
            IJ.setTool("rectangle")
        self.redraw()


class Btn(ActionListener):
    def __init__(self, fn):
        self.fn = fn

    def actionPerformed(self, e):
        try:
            self.fn()
        except Exception, ex:
            IJ.log("SACHET review: " + str(ex))


def ask(D, adj, c, i, n, prev):
    from ij.gui import NonBlockingGenericDialog
    state = {"add": False}
    gd = NonBlockingGenericDialog("SACHET review  %s  (%d / %d)" % (c["candidate_id"], i + 1, n))
    gd.addMessage("Answer the three questions on the card, then choose. Frames are 1-based (ImageJ slider).")
    dflt = prev.get("decision") if prev and prev.get("decision") in ("accept", "reject", "unsure") else "unsure"
    gd.addRadioButtonGroup("Decision", ["accept", "reject", "unsure"], 1, 3, dflt)
    gd.addStringField("Comment", (prev or {}).get("comment", ""), 45)
    gd.addCheckbox("Use the adjusted box / seed / frames below", False)
    v = adj.v
    gd.addNumericField("Crop first frame", L.inum(v["crop_f0"]) + 1, 0)
    gd.addNumericField("Crop last frame", L.inum(v["crop_f1"]) + 1, 0)
    gd.addMessage("Box: move the yellow rectangle in 'SACHET adjust'. Seed: press Toggle, go to the seed frame and\n"
                  "drag the point onto the lumen. The seed frame must be the first frame to track.")
    gd.addButton("Toggle box / seed ROI", Btn(adj.toggle))

    def add_mode():
        state["add"] = True
        gd.dispose()
    gd.addButton("Add missed event...", Btn(add_mode))
    gd.enableYesNoCancel("Save & next", "Back")
    gd.setCancelLabel("Stop & save")
    gd.showDialog()
    if state["add"]:
        return "add", None
    if gd.wasCanceled():
        return "stop", None
    decision = gd.getNextRadioButton()
    comment = gd.getNextString()
    use_adj = gd.getNextBoolean()
    ff0 = int(gd.getNextNumber()) - 1; ff1 = int(gd.getNextNumber()) - 1
    if not gd.wasOKed():
        return "back", None
    adj.capture()
    vals = base_values(c, prev)
    if use_adj:
        vals.update(dict((k, adj.v[k]) for k in ("crop_x0", "crop_y0", "crop_w", "crop_h", "seed_x", "seed_y", "seed_frame")))
        T = D["T"]
        vals["crop_f0"] = max(0, min(ff0, T - 1)); vals["crop_f1"] = max(0, min(max(ff1, vals["crop_f0"]), T - 1))
        sf = L.inum(vals["seed_frame"])
        if sf < vals["crop_f0"] or sf > vals["crop_f1"]:
            comment = (comment + " [seed frame outside crop frames: crop_f0 set to the seed frame]").strip()
            vals["crop_f0"] = min(sf, vals["crop_f1"])
    return "next", dict(decision=decision, comment=comment, **vals)


def add_missed(D, adj, dec, box_default):
    from ij.gui import NonBlockingGenericDialog
    imp = adj.imp
    imp.killRoi(); IJ.setTool("point")
    T = D["T"]
    gd = NonBlockingGenericDialog("SACHET - add a missed event")
    gd.addMessage("In 'SACHET adjust': go to the FIRST frame where the missed endosome is seen, click on its lumen\n"
                  "with the point tool, then enter the frame range and press OK (Cancel = back to the card).")
    gd.addNumericField("Last frame of the event", min(imp.getT() + 20, T), 0)
    gd.addNumericField("Frames before the seed to include", 0, 0)
    gd.addNumericField("Box size (px)", box_default, 0)
    gd.addStringField("Comment", "", 45)
    gd.showDialog()
    if gd.wasCanceled():
        return None
    last = int(gd.getNextNumber()) - 1; before = int(gd.getNextNumber()); bsz = int(gd.getNextNumber())
    comment = gd.getNextString()
    roi = imp.getRoi()
    if roi is None or not isinstance(roi, PointRoi):
        IJ.showMessage("SACHET", "No point placed - nothing added.")
        return None
    fp = roi.getFloatPolygon()
    sx, sy = fp.xpoints[0] - 0.5, fp.ypoints[0] - 0.5
    sf = imp.getT() - 1
    half = bsz // 2
    x0 = int(min(max(round(sx) - half, 0), max(D["W"] - bsz, 0))); y0 = int(min(max(round(sy) - half, 0), max(D["H"] - bsz, 0)))
    k = 1
    while ("M%03d" % k) in dec:
        k += 1
    mid = "M%03d" % k
    return dict(candidate_id=mid, decision="added", comment=comment, crop_x0=x0, crop_y0=y0,
                crop_w=min(bsz, D["W"] - x0), crop_h=min(bsz, D["H"] - y0), crop_f0=max(0, sf - before),
                crop_f1=max(sf, min(last, T - 1)), seed_x=round(sx, 3), seed_y=round(sy, 3), seed_frame=sf)


def review(D):
    if GraphicsEnvironment.isHeadless():
        IJ.log("SACHET review: headless session - use render_only=true")
        return
    dec = load_decisions()
    cands = D["cands"]; n = len(cands)
    if n == 0:
        IJ.showMessage("SACHET review", "No candidates in candidates.csv.")
        return
    i = 0
    while i < n and cands[i]["candidate_id"] in dec:
        i += 1
    if i >= n:
        IJ.showMessage("SACHET review", "All %d candidates already have a decision.\nStarting again from the first "
                                        "card so that decisions can be revised." % n)
        i = 0
    widths = sorted([L.inum(c.get("crop_w"), 47) for c in cands]); box_default = widths[len(widths) // 2]
    adj = Adjust(D)
    card_imp = None
    while 0 <= i < n:
        c = cands[i]; cid = c["candidate_id"]
        prev = dec.get(cid)
        t_show = time.time()
        cp, info = render_card(D, c, max_cols, i, n, override=base_values(c, prev) if prev else None)
        save_card(cp, cid)
        if card_imp is None or card_imp.getWindow() is None:
            card_imp = ImagePlus("SACHET card %s" % cid, cp); card_imp.show()
        else:
            card_imp.setProcessor(cp); card_imp.setTitle("SACHET card %s" % cid)
        adj.set(base_values(c, prev), D["tracks"].get(c.get("track_id"), []))
        action, res = ask(D, adj, c, i, n, prev)
        spent = time.time() - t_show
        if action == "add":
            row = add_missed(D, adj, dec, box_default)
            if row is not None:
                row.update(reviewer=reviewer, timestamp_iso=time.strftime("%Y-%m-%dT%H:%M:%S"), review_seconds=round(spent, 1))
                dec[row["candidate_id"]] = row
                write_decisions(D, dec)
                IJ.log("added %s at (%.1f, %.1f), frame %d" % (row["candidate_id"], row["seed_x"], row["seed_y"], row["seed_frame"] + 1))
            continue
        if action == "stop":
            break
        if action == "back":
            i = max(0, i - 1)
            continue
        acc = L.fnum((prev or {}).get("review_seconds"), 0.0)
        res.update(candidate_id=cid, reviewer=reviewer, timestamp_iso=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   review_seconds=round(acc + spent, 1))
        dec[cid] = res
        write_decisions(D, dec)
        if any([abs(L.fnum(res.get(k)) - L.fnum(c.get(k))) > 1e-6 for k in ("crop_x0", "crop_y0", "crop_w", "crop_h",
                                                                           "crop_f0", "crop_f1", "seed_x", "seed_y")]):
            cp2, _ = render_card(D, c, max_cols, i, n, override=base_values(c, res))
            save_card(cp2, cid)
        i += 1
    write_decisions(D, dec)
    na = len([r for r in dec.values() if r.get("decision") == "accept"])
    cnt = {}
    for r in dec.values():
        cnt[r.get("decision")] = cnt.get(r.get("decision"), 0) + 1
    L.add_run_log_key(RUN, "stage3_review", dict(script=VERSION, date=time.strftime("%Y-%m-%dT%H:%M:%S"), reviewer=reviewer,
                                                 n_candidates=n, decisions=cnt,
                                                 review_seconds_total=sum([L.fnum(r.get("review_seconds"), 0) for r in dec.values()])))
    IJ.log("SACHET review: %d decisions saved (%d accepted) -> %s" % (len(dec), na, DEC_PATH))
    IJ.showMessage("SACHET review", "%d decisions saved (%d accepted, %d added).\n%s\nNext: SACHET_4_Export_Events." %
                   (len(dec), na, len([k for k in dec if k.startswith("M")]), DEC_PATH))


D = load_run()
IJ.log("%s: %d candidates, %d with a SACHET pre-run, pixel %.4f um, frame interval %.2f s" %
       (VERSION, len(D["cands"]), len(D["pre"]), D["px"], D["dt"]))
if render_only:
    render_all(D)
else:
    review(D)
