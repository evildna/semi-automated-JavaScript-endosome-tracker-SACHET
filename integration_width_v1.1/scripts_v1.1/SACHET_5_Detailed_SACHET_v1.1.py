#@ File (label="Run folder", style="directory") run_dir
#@ String (label="Mode", choices={"interactive", "unattended", "unattended_auto_reseed"}, value="interactive") mode
#@ String (label="Only these event ids (comma-separated; empty = all)", value="") only_ids
#@ Boolean (label="Re-run events that already have a result", value=false) overwrite
#@ String (label="Seeds table (empty = <run>/events/seeds.csv)", value="") seeds_table
#@ ScriptService scriptService
"""SACHET_5_Detailed_SACHET.py -- stage 5 of the SACHET Fiji pipeline (version 1.0.0).

Detailed SACHET analysis of the events exported by SACHET_4_Export_Events (accepted + added [+ unsure]):
  input   <run>/events/seeds.csv + <run>/events/<event_id>.tif      (or another seeds table with the same columns)
  output  <run>/sachet/<event_id>/  Polygon Metric.csv, Values.csv, contours.csv, RoiSet.zip, params.txt, reseeds.csv,
                                    trace.png (SACHET Rab5/Rab7 membrane traces + arctan fits)
          <run>/sachet/sachet_summary.csv   event_id, frames_tracked, reseeds, tau_rab5_s, t0_rab5_s, r2_rab5,
                                    tau_rab7_s, t0_rab7_s, r2_rab7, lag_s, median_radius_um, notes (+ A_rab5, A_rab7,
                                    mode, runtime_s, pixel_um, frame_interval_s, crop_f0, seed_frame)
          <run>/sachet/results_combined.csv  one row per event: the SACHET summary joined with the review decision,
                                    the stage-1 candidate values (prefix s1_) and the SACHET pre-run (prefix prerun_)
          <run>/sachet/sachet_log.json
Mode 'interactive' (default) = the original SACHET behaviour for every event, one after the other: the crop opens,
SACHET tracks from the seed, asks for a new seed when the contour is lost ('Pick a point to continue' - click on the
lumen and press OK, or Cancel to end the track) and then offers frame-by-frame correction (go to a frame, place a
point, OK; Cancel when done). 'unattended' ends the track when lost; 'unattended_auto_reseed' skips lost frames.
Times t0 are RECORDING times of the analysis image (crop_f0 added), comparable with candidates.csv; tau and lag in s.
Resumes: events with params.txt are only re-summarised unless 'overwrite'.
"""
import sys, os, time, json
sys.dont_write_bytecode = True
from java.lang import System
from ij import IJ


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

VERSION = "SACHET_5_Detailed_SACHET_v1.1.py 1.1.0 (copy of SACHET_5_Detailed_SACHET.py 1.0.0; loads scripts_v1.1/sachet_run_lib.py -> v1.1 JS)"
run = run_dir.getAbsolutePath()
seeds_csv = seeds_table.strip() if seeds_table and seeds_table.strip() else os.path.join(run, "events", "seeds.csv")
out_root = os.path.join(run, "sachet")
if not os.path.isfile(seeds_csv):
    IJ.error("SACHET detailed run", "No seeds table:\n" + seeds_csv + "\nRun SACHET_4_Export_Events first.")
    raise SystemExit
if mode == "interactive":
    from java.awt import GraphicsEnvironment
    if GraphicsEnvironment.isHeadless():
        IJ.log("headless session: interactive mode not possible -> unattended")
        mode = "unattended"
ids = [s.strip() for s in only_ids.split(",") if s.strip()] if only_ids else None
L.ensure_dir(out_root)
log = []
t0 = time.time()
rows = L.run_events(scriptService, run, seeds_csv, out_root, "sachet_summary.csv", mode, only_ids=ids,
                    overwrite=overwrite, extra_dirs=[LIBDIR], log=log, prerun=False)
elapsed = time.time() - t0

# ---------------------------------------------------------------- combined results table
cands = dict((r.get("candidate_id"), r) for r in L.read_csv(os.path.join(run, "candidates.csv")))
decs = dict((r.get("candidate_id"), r) for r in L.read_csv(os.path.join(run, "review", "review_decisions.csv")))
pre = dict((r.get("event_id"), r) for r in L.read_csv(os.path.join(run, "sachet_prerun", "prerun_summary.csv")))
seeds = dict((r.get("event_id"), r) for r in L.read_csv(seeds_csv))
S1 = ["track_id", "score", "r2_rab5", "r2_rab7", "t0_rab5_s", "t0_rab7_s", "tau_rab5_s", "tau_rab7_s", "dt0_s",
      "radius_px", "ring_resolvable", "partial", "flags"]
PR = ["frames_tracked", "tracked_fraction", "lost_at_frame", "tau_rab5_s", "tau_rab7_s", "lag_s", "r2_rab5", "r2_rab7"]
header = L.SUMMARY_COLS + ["decision", "comment", "reviewer", "review_seconds", "source_candidate", "crop_file",
                           "source_image", "preset"] + ["s1_" + k for k in S1] + ["prerun_" + k for k in PR]
comb = []
for r in L.read_csv(os.path.join(out_root, "sachet_summary.csv")):
    eid = r.get("event_id")
    sd = seeds.get(eid, {})
    src = sd.get("candidate_id") or sd.get("source_candidate") or eid
    d = decs.get(src, decs.get(eid, {}))
    c = cands.get(src, {})
    p = pre.get(src, {})
    row = dict(r)
    row.update(decision=d.get("decision", ""), comment=d.get("comment", ""), reviewer=d.get("reviewer", ""),
               review_seconds=d.get("review_seconds", ""), source_candidate=src, crop_file=sd.get("crop_file", ""),
               source_image=sd.get("source_image", ""), preset=sd.get("preset", ""))
    for k in S1:
        row["s1_" + k] = c.get(k, "")
    for k in PR:
        row["prerun_" + k] = p.get(k, "")
    comb.append(row)
L.write_csv(os.path.join(out_root, "results_combined.csv"), header, comb)
info = dict(script=VERSION, lib=L.LIB_VERSION, date=time.strftime("%Y-%m-%dT%H:%M:%S"), run_dir=run, mode=mode,
            seeds_table=seeds_csv, sachet_script=L.find_js([LIBDIR]), imagej=IJ.getFullVersion(), n_events=len(rows),
            runtime_total_s=elapsed, runtime_per_event_s=dict((q["event_id"], L.fnum(q.get("runtime_s"))) for q in rows),
            log=log)
f = open(os.path.join(out_root, "sachet_log.json"), "w")
json.dump(info, f, indent=1)
f.close()
L.add_run_log_key(run, "stage5_detailed_sachet", dict((k, v) for k, v in info.items() if k != "log"))
IJ.log("SACHET detailed run finished: %d events, %.1f s -> %s" % (len(rows), elapsed, out_root))
