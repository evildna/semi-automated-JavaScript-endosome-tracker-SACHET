#@ File (label="Run folder (output folder of SACHET 1)", style="directory") run_dir
#@ Boolean (label="Also export events marked 'unsure'", value=false) include_unsure
#@ Boolean (label="Also write raw-resolution events (events_raw/)", value=true) write_raw
#@ Boolean (label="Raw events: apply the preset Gaussian smoothing", value=false) raw_apply_gaussian
#@ String (label="Decisions file (empty = <run>/review/review_decisions.csv)", value="") decisions_file
#@ String (label="Events folder name (events -> events/ and events_raw/)", value="events") events_folder
#@ String (label="Raw image (empty = input path recorded in run_log.json)", value="") raw_image_override
"""SACHET_4_Export_Events.py -- SACHET pipeline, script 4 of 5 (Fiji Jython).

Exports the events the reviewer accepted (decision 'accept'), created ('added', ids M###) and optionally marked 'unsure'
in <run>/review/review_decisions.csv as ISOLATED EVENTS for the detailed SACHET analysis (script 5):
  <run>/events/<event_id>.tif        T x C x Y x X crop of <run>/analysis_image.tif (analysis grid, SACHET-ready,
                                     C0 = Rab5, C1 = Rab7, calibrated) over the (possibly edited) box and frames
  <run>/events/seeds.csv             seeds in CROP coordinates, LINE_LENGTH,
                                     PSF_SIGMA, NUM_ANGLES ... (schema: docs/FORMATS.md, crops/seeds.csv); pixel-index
                                     convention (pixel i centred at x = i), as SACHET itself uses
  <run>/events/export_log.csv        seed source (user | sachet_prerun | detector) and notes per event
  <run>/events_raw/<event_id>.tif    the same box and frames on the ORIGINAL raw pixel grid (native pixel size, no binning,
                                     preset projection; Gaussian only if 'apply the preset Gaussian' is ticked)
  <run>/events_raw/mapping.csv       analysis <-> raw box mapping (bin factor, offsets, raw seed);
                                     raw_index = (analysis_index + 0.5) x bin_factor - 0.5
and adds the key 'stage4_export_events' to <run>/run_log.json.
Seed of each event (FORMATS.md 3.7): the reviewer's seed if it was edited (or the event was added); otherwise the centre
of the SACHET pre-run contour (<run>/sachet_prerun/<id>/contours.csv) on the first pre-run frame >= the seed frame;
otherwise the detector seed from candidates.csv.

Menu: Plugins > SACHET > SACHET 4 Export Events.
Headless: fiji-macos-arm64 --heap 8g -Djava.awt.headless=true --run SACHET_4_Export_Events.py "run_dir='/path/run'"
"""
import os, math, json, csv, time, datetime

from java.awt import Color, GraphicsEnvironment
from java.lang import System
from java.util import Arrays
from jarray import zeros as jzeros

from ij import IJ, ImagePlus, ImageStack, CompositeImage
from ij.process import FloatProcessor, Blitter
from ij.plugin.filter import GaussianBlur, RankFilters

SCRIPT_NAME = "SACHET_4_Export_Events"
SCRIPT_VERSION = "1.1.1"  # 1.1.1: export seed from roi_index 1 (same contour as the review card)
NAN = float("nan")
SEED_HEADER = ["event_id", "crop_file", "pixel_um", "frame_interval_s", "seed_x", "seed_y", "seed_frame", "LINE_LENGTH",
               "PSF_SIGMA", "NUM_ANGLES", "preset", "source_image", "crop_x0", "crop_y0", "crop_f0", "crop_f1"]
MAP_HEADER = ["event_id", "raw_file", "raw_image", "bin_factor", "raw_pixel_um", "analysis_pixel_um", "analysis_x0",
              "analysis_y0", "analysis_w", "analysis_h", "raw_x0", "raw_y0", "raw_w", "raw_h", "f0", "f1", "projection",
              "gaussian_sigma_px_applied", "raw_seed_x", "raw_seed_y", "seed_frame"]
LOG_HEADER = ["event_id", "decision", "seed_source", "seed_x", "seed_y", "seed_frame", "prerun_frame_used", "radius_px",
              "LINE_LENGTH", "crop_file", "raw_file", "n_frames", "notes"]


class PipelineError(Exception):
    pass


def log(msg):
    IJ.log("[SACHET 4] " + msg)


def headless():
    return GraphicsEnvironment.isHeadless()


def fl(v, default=NAN):
    try:
        if v is None or str(v).strip() == "":
            return default
        return float(v)
    except Exception:
        return default


def isfin(v):
    return v is not None and not (math.isnan(v) or math.isinf(v))


def fnum(v, nd=4):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, (int, long)):
        return str(v)
    if isinstance(v, basestring):
        return v
    v = float(v)
    if math.isnan(v) or math.isinf(v):
        return ""
    return ("%." + str(nd) + "f") % v


def read_csv(path):
    f = open(path, "rb")
    try:
        return [dict((k.strip(), (v or "").strip()) for k, v in r.items() if k is not None) for r in csv.DictReader(f)]
    finally:
        f.close()


def write_csv(path, header, rows):
    f = open(path, "wb")
    try:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([fnum(r.get(h)) for h in header])
    finally:
        f.close()


# ------------------------------------------------------------------ projection (same code as SACHET_1_Find_Candidates)
def stack_percentiles(fps, plist):
    n = sum(fp.getWidth() * fp.getHeight() for fp in fps)
    buf = jzeros(n, 'f')
    pos = 0
    for fp in fps:
        px = fp.getPixels()
        System.arraycopy(px, 0, buf, pos, len(px))
        pos += len(px)
    Arrays.sort(buf)
    out = []
    for p in plist:
        k = (n - 1) * p / 100.0
        f = int(math.floor(k))
        c = min(f + 1, n - 1)
        out.append(buf[f] + (buf[c] - buf[f]) * (k - f))
    return out


def mip(planes):
    out = planes[0].duplicate()
    for p in planes[1:]:
        out.copyBits(p, 0, 0, Blitter.MAX)
    return out


def bestfocus3(planes_c0, planes_c1):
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


def make_hyperstack(title, frames, px_um, dt):
    w, h = frames[0][0].getWidth(), frames[0][0].getHeight()
    st = ImageStack(w, h)
    for t, fr in enumerate(frames):
        for c in range(2):
            st.addSlice("c%d_t%d" % (c, t), fr[c])
    imp = ImagePlus(title, st)
    imp.setDimensions(2, 1, len(frames))
    imp.setOpenAsHyperStack(True)
    cal = imp.getCalibration()
    cal.pixelWidth = px_um
    cal.pixelHeight = px_um
    cal.pixelDepth = 1.0
    cal.setUnit("micron")
    cal.frameInterval = dt
    cal.setTimeUnit("sec")
    imp.setCalibration(cal)
    ci = CompositeImage(imp, CompositeImage.COMPOSITE)
    try:
        from ij.process import LUT
        ci.setChannelLut(LUT.createLutFromColor(Color.MAGENTA), 1)
        ci.setChannelLut(LUT.createLutFromColor(Color.GREEN), 2)
    except Exception:
        pass
    for c in range(2):
        ci.setC(c + 1)
        ci.resetDisplayRange()
    ci.setC(1)
    return ci


def open_image(path):
    imp = None
    if path.lower().endswith((".tif", ".tiff")):
        imp = IJ.openImage(path)
    if imp is None:
        try:
            from loci.plugins import BF
            imps = BF.openImagePlus(path)
            if imps is not None and len(imps) > 0:
                imp = imps[0]
        except Exception, e:
            log("Bio-Formats could not open %s: %s" % (path, e))
    if imp is None:
        imp = IJ.openImage(path)
    return imp


def raw_event(raw, chans, x0, y0, w, h, f0, f1, projection, gsig, margin):
    """crop of the raw image (native grid) over [x0, x0+w) x [y0, y0+h), frames f0..f1, channels chans, projected."""
    RW, RH = raw.getWidth(), raw.getHeight()
    Z = raw.getNSlices()
    mx0, my0 = max(0, x0 - margin), max(0, y0 - margin)
    mx1, my1 = min(RW, x0 + w + margin), min(RH, y0 + h + margin)
    gb = GaussianBlur()
    frames = []
    st = raw.getStack()
    for t in range(f0, f1 + 1):
        per_c = []
        for c in chans:
            planes = []
            for z in range(Z):
                ip = st.getProcessor(raw.getStackIndex(c + 1, z + 1, t + 1))
                ip.setRoi(mx0, my0, mx1 - mx0, my1 - my0)
                fp = ip.crop().convertToFloatProcessor()
                if gsig > 0:
                    gb.blurGaussian(fp, gsig, gsig, 0.002)
                planes.append(fp)
            per_c.append(planes)
        if Z == 1 or projection == "none":
            p0, p1 = per_c[0][0], per_c[1][0]
        elif projection == "bestfocus3":
            p0, p1 = bestfocus3(per_c[0], per_c[1])
        else:
            p0, p1 = mip(per_c[0]), mip(per_c[1])
        fr = []
        for p in (p0, p1):
            p.setRoi(x0 - mx0, y0 - my0, w, h)
            fr.append(p.crop())
        frames.append(fr)
    return frames


def contour_centre(prerun_dir, cid, pre_seed, seed_frame_an, f0, f1):
    """centre of the SACHET pre-run contour on the first pre-run frame whose analysis frame is >= max(seed_frame_an, f0)
    and <= f1. Returns (x_an, y_an, frame_an) in analysis pixel-index coordinates, or None."""
    p = os.path.join(prerun_dir, cid, "contours.csv")
    if pre_seed is None or not os.path.isfile(p):
        return None
    pcx0, pcy0, pcf0 = fl(pre_seed["crop_x0"]), fl(pre_seed["crop_y0"]), int(fl(pre_seed["crop_f0"]))
    # Use the SAME ROI the review card draws: roi_index 1 = SACHET contour polygon (see the header of
    # SACHET_Endosome_Tracking_pipeline.js and sachet_run_lib.read_contours); fall back to roi_index 0 only for frames
    # where no roi_index 1 exists. (v1.0.1 fix: v1.0 used roi_index 0, which differed from the card by 0.5-2 px.)
    by_ri = {}
    for r in read_csv(p):
        try:
            fr, ri = int(float(r["frame"])), int(float(r.get("roi_index", 0) or 0))
            x, y = float(r["x"]), float(r["y"])
        except Exception:
            continue
        by_ri.setdefault(fr, {}).setdefault(ri, []).append((x, y))
    byf = {}
    for fr, d in by_ri.items():
        if 1 in d:
            byf[fr] = d[1]
        elif 0 in d:
            byf[fr] = d[0]
    lo = max(seed_frame_an, f0)
    for fr in sorted(byf):
        fa = pcf0 + fr - 1                       # contours.csv frames are 1-based ImageJ T of the pre-run crop
        if fa < lo or fa > f1 or len(byf[fr]) < 3:
            continue
        xs = [v[0] for v in byf[fr]]
        ys = [v[1] for v in byf[fr]]
        cx = sum(xs) / len(xs) + pcx0            # SACHET outputs are pixel-index coordinates of the crop
        cy = sum(ys) / len(ys) + pcy0
        return cx, cy, fa
    return None


def main():
    T0 = time.time()
    run = str(run_dir)
    rl_path = os.path.join(run, "run_log.json")
    if not os.path.isfile(rl_path):
        raise PipelineError("no run_log.json in %s - choose the output folder of SACHET 1" % run)
    f = open(rl_path)
    RL = json.load(f)
    f.close()
    px = float(RL["analysis_pixel_um"])
    raw_px = float(RL["raw_pixel_um"])
    b = int(RL["bin_factor"])
    dt = float(RL["frame_interval_s"])
    preset = RL.get("preset", {})
    psf = float(RL.get("sachet_psf_sigma_px", RL["psf_sigma_px"]))       # SACHET PSF_SIGMA (preset 'sachet' block)
    projection = RL.get("projection", "mip")
    gsig = float(RL.get("gaussian_sigma_px", 0.0))
    obj_r_px = float(RL.get("object_radius_px", 3.0))
    lmin = int(RL.get("sachet_line_length_min", preset.get("sachet", {}).get("line_length_min",
                                                                        preset.get("crop", {}).get("line_length_min", 13))))
    nang = int(preset.get("crop", {}).get("num_angles", 20))
    chans = [int(RL["rab5_channel"]), int(RL["rab7_channel"])]
    raw_path = raw_image_override.strip() if raw_image_override and raw_image_override.strip() else RL["input_path"]

    dec_path = decisions_file.strip() if decisions_file and decisions_file.strip() else os.path.join(run, "review", "review_decisions.csv")
    if not os.path.isfile(dec_path):
        raise PipelineError("no decisions file %s - review the candidates first (SACHET 3)" % dec_path)
    cands = dict((r["candidate_id"], r) for r in read_csv(os.path.join(run, "candidates.csv")))
    last = {}
    order = []
    for r in read_csv(dec_path):
        cid = r.get("candidate_id", "")
        if not cid:
            continue
        if cid not in last:
            order.append(cid)
        last[cid] = r                                     # FORMATS.md 3.8: the last row wins
    keep = ("accept", "added") + (("unsure",) if include_unsure else ())
    sel = [cid for cid in order if last[cid].get("decision", "").strip().lower() in keep]
    log("%d decisions, exporting %d events (%s)" % (len(order), len(sel), ", ".join(keep)))

    ev_dir = os.path.join(run, events_folder)
    raw_dir = os.path.join(run, events_folder + "_raw")
    for d in [ev_dir] + ([raw_dir] if write_raw else []):
        if not os.path.isdir(d):
            os.makedirs(d)
    pre_seeds = {}
    ps = os.path.join(run, "prerun_crops", "seeds.csv")
    if os.path.isfile(ps):
        pre_seeds = dict((r["event_id"], r) for r in read_csv(ps))
    prerun_dir = os.path.join(run, "sachet_prerun")

    t0 = time.time()
    ana = IJ.openImage(os.path.join(run, "analysis_image.tif"))
    if ana is None:
        raise PipelineError("cannot open analysis_image.tif in " + run)
    W, H, T = ana.getWidth(), ana.getHeight(), ana.getNFrames()
    ast = ana.getStack()
    raw = None
    if write_raw and sel:
        raw = open_image(raw_path)
        if raw is None:
            raise PipelineError("cannot open the raw image %s (set 'Raw image' to its new location)" % raw_path)
        exp = (RL["raw_dims"]["width"], RL["raw_dims"]["height"], RL["raw_dims"]["frames"])
        got = (raw.getWidth(), raw.getHeight(), raw.getNFrames())
        if got != exp:
            if raw.getNFrames() == 1 and raw.getNSlices() == exp[2]:
                raw.setDimensions(raw.getNChannels(), 1, raw.getNSlices())
            else:
                raise PipelineError("raw image dimensions %s differ from run_log.json %s" % (got, exp))
    t_open = time.time() - t0
    margin = int(math.ceil(4 * gsig)) + (48 if projection == "bestfocus3" else 0) if (raw_apply_gaussian or projection == "bestfocus3") else 0
    g_raw = gsig if raw_apply_gaussian else 0.0

    seeds, maps, logs = [], [], []
    t_crop = t_raw = 0.0
    for cid in sel:
        r = last[cid]
        c = cands.get(cid)
        notes = []
        dec = r.get("decision", "").strip().lower()

        def pick(key):
            v = fl(r.get(key))
            if not isfin(v) and c is not None:
                v = fl(c.get(key))
            return v
        x0, y0, w, h = [pick(k) for k in ("crop_x0", "crop_y0", "crop_w", "crop_h")]
        f0, f1 = pick("crop_f0"), pick("crop_f1")
        sx, sy, sf = pick("seed_x"), pick("seed_y"), pick("seed_frame")
        if not all(isfin(v) for v in (x0, y0, w, h, f0, f1)):
            notes.append("incomplete box/frames - skipped")
            logs.append(dict(event_id=cid, decision=dec, notes="; ".join(notes)))
            log("%s: incomplete box or frames, skipped" % cid)
            continue
        x0, y0, w, h, f0, f1 = int(round(x0)), int(round(y0)), int(round(w)), int(round(h)), int(round(f0)), int(round(f1))
        w, h = max(3, min(w, W)), max(3, min(h, H))
        nx0, ny0 = min(max(0, x0), W - w), min(max(0, y0), H - h)
        if (nx0, ny0) != (x0, y0):
            notes.append("box shifted into the image by (%d, %d)" % (nx0 - x0, ny0 - y0))
        x0, y0 = nx0, ny0
        nf0, nf1 = max(0, f0), min(T - 1, f1)
        if (nf0, nf1) != (f0, f1):
            notes.append("frames clipped to %d-%d" % (nf0, nf1))
        f0, f1 = nf0, nf1
        if f1 - f0 < 1:
            logs.append(dict(event_id=cid, decision=dec, notes="fewer than 2 frames - skipped"))
            continue
        # ---- seed
        edited = (c is None) or dec == "added"
        if c is not None and not edited:
            edited = (abs(sx - fl(c["seed_x"])) > 0.5 or abs(sy - fl(c["seed_y"])) > 0.5 or
                      int(round(sf)) != int(round(fl(c["seed_frame"]))))
        source, pre_frame = "detector", ""
        if edited:
            source = "user"
        else:
            cc = contour_centre(prerun_dir, cid, pre_seeds.get(cid), int(round(sf)), f0, f1)
            if cc is not None:
                sx, sy, sf = cc
                source, pre_frame = "sachet_prerun", int(cc[2])
        if not all(isfin(v) for v in (sx, sy, sf)):
            sx, sy, sf = x0 + (w - 1) / 2.0, y0 + (h - 1) / 2.0, f0
            source = "box_centre"
            notes.append("no seed given: box centre on the first frame")
        sf = int(round(sf))
        if sf < f0 or sf > f1:
            notes.append("seed frame %d outside the frames, moved to %d" % (sf, min(max(sf, f0), f1)))
            sf = min(max(sf, f0), f1)
        if not (x0 <= sx <= x0 + w - 1 and y0 <= sy <= y0 + h - 1):
            notes.append("WARNING: seed outside the box")
        rad = fl(c.get("radius_px")) if c is not None else NAN
        if not isfin(rad):
            rad = obj_r_px
            notes.append("radius = preset object radius")
        LL = max(lmin, int(math.ceil(1.4 * rad + 4)))
        # ---- analysis-grid event
        ta = time.time()
        frames = []
        for t in range(f0, f1 + 1):
            fr = []
            for ch in range(2):
                ip = ast.getProcessor(ana.getStackIndex(ch + 1, 1, t + 1)).duplicate()
                ip.setRoi(x0, y0, w, h)
                fr.append(ip.crop())
            frames.append(fr)
        cimp = make_hyperstack(cid, frames, px, dt)
        cfile = cid + ".tif"
        IJ.saveAsTiff(cimp, os.path.join(ev_dir, cfile))
        seed_cx, seed_cy, seed_cf = sx - x0, sy - y0, sf - f0          # pixel-index convention of the crop
        seeds.append(dict(event_id=cid, crop_file=cfile, pixel_um=px, frame_interval_s=dt, seed_x=seed_cx, seed_y=seed_cy,
                          seed_frame=seed_cf, LINE_LENGTH=LL, PSF_SIGMA=psf, NUM_ANGLES=nang, preset=RL.get("preset_name", ""),
                          source_image=raw_path, crop_x0=x0, crop_y0=y0, crop_f0=f0, crop_f1=f1))
        t_crop += time.time() - ta
        # ---- raw-grid event
        rfile = ""
        if raw is not None:
            tb = time.time()
            rx0, ry0, rw, rh = x0 * b, y0 * b, w * b, h * b
            rfr = raw_event(raw, chans, rx0, ry0, rw, rh, f0, f1, projection, g_raw, margin)
            rimp = make_hyperstack(cid + "_raw", rfr, raw_px, dt)
            rfile = cid + ".tif"
            IJ.saveAsTiff(rimp, os.path.join(raw_dir, rfile))
            maps.append(dict(event_id=cid, raw_file=rfile, raw_image=raw_path, bin_factor=b, raw_pixel_um=raw_px,
                             analysis_pixel_um=px, analysis_x0=x0, analysis_y0=y0, analysis_w=w, analysis_h=h, raw_x0=rx0,
                             raw_y0=ry0, raw_w=rw, raw_h=rh, f0=f0, f1=f1, projection=projection,
                             gaussian_sigma_px_applied=g_raw, raw_seed_x=(seed_cx + 0.5) * b - 0.5,
                             raw_seed_y=(seed_cy + 0.5) * b - 0.5,
                             seed_frame=seed_cf))
            t_raw += time.time() - tb
        logs.append(dict(event_id=cid, decision=dec, seed_source=source, seed_x=seed_cx, seed_y=seed_cy, seed_frame=seed_cf,
                         prerun_frame_used=pre_frame, radius_px=rad, LINE_LENGTH=LL, crop_file=cfile, raw_file=rfile,
                         n_frames=f1 - f0 + 1, notes="; ".join(notes)))
        log("%s (%s): box %d,%d %dx%d frames %d-%d, seed from %s%s" % (cid, dec, x0, y0, w, h, f0, f1, source,
                                                                       (" [" + "; ".join(notes) + "]") if notes else ""))
    write_csv(os.path.join(ev_dir, "seeds.csv"), SEED_HEADER, seeds)
    write_csv(os.path.join(ev_dir, "export_log.csv"), LOG_HEADER, logs)
    if raw is not None:
        write_csv(os.path.join(raw_dir, "mapping.csv"), MAP_HEADER, maps)
    # ---- run log
    RL["stage4_export_events"] = dict(script=SCRIPT_NAME, script_version=SCRIPT_VERSION,
                                      date_iso=datetime.datetime.now().isoformat(), decisions_file=dec_path,
                                      include_unsure=bool(include_unsure), exported_decisions=list(keep),
                                      events_folder=ev_dir, events_raw_folder=raw_dir if raw is not None else None,
                                      raw_image=raw_path if raw is not None else None,
                                      raw_apply_gaussian=bool(raw_apply_gaussian), raw_margin_px=margin,
                                      coordinate_convention="pixel index (pixel i centred at x = i) in seeds.csv, mapping.csv",
                                      raw_mapping="raw_index = (analysis_index + 0.5) * bin_factor - 0.5; raw_x0 = analysis_x0 * bin_factor",
                                      sachet_psf_sigma_px=psf, line_length_min=lmin,
                                      counts=dict(n_decisions=len(order), n_selected=len(sel), n_exported=len(seeds),
                                                  n_raw=len(maps),
                                                  seed_sources=dict((s, sum(1 for l in logs if l.get("seed_source") == s))
                                                                    for s in ("user", "sachet_prerun", "detector", "box_centre"))),
                                      runtimes_s=dict(open_s=round(t_open, 2), crop_s=round(t_crop, 2), raw_s=round(t_raw, 2),
                                                      total_s=round(time.time() - T0, 2)))
    tmp = rl_path + ".tmp"
    f = open(tmp, "w")
    f.write(json.dumps(RL, indent=1, sort_keys=True))
    f.close()
    os.rename(tmp, rl_path)
    log("done: %d events -> %s%s in %.1f s" % (len(seeds), ev_dir, (" and " + raw_dir) if raw is not None else "",
                                              time.time() - T0))
    ana.close()
    if raw is not None:
        raw.close()


def release_imagej_threads():
    """headless only: shut down ImageJ's shared ThreadUtil executor so that the JVM can exit (see SACHET 1)."""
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
        IJ.log("[SACHET 4] ERROR: " + str(e))
        if not headless():
            IJ.error("SACHET 4 - Export events", str(e))
        else:
            print("SACHET 4 ERROR: " + str(e))
finally:
    release_imagej_threads()
