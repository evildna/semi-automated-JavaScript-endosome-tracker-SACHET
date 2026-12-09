#@ File (label="Run folder (output of SACHET_1_Find_Candidates)", style="directory") run_dir
#@ String (label="Mode", choices={"unattended", "unattended_auto_reseed"}, value="unattended") mode
#@ String (label="Only these candidate ids (comma-separated; empty = all)", value="") only_ids
#@ Boolean (label="Re-run candidates that already have a pre-run", value=false) overwrite
#@ ScriptService scriptService
# -*- coding: utf-8 -*-
"""SACHET_2_PreRun_SACHET.py -- stage 2 of the SACHET Fiji pipeline (version 1.0.0).

Runs SACHET (SACHET_Endosome_Tracking_pipeline.js) UNATTENDED on every provisional crop written by stage 1, so that
the review cards of stage 3 can show SACHET's own contour and membrane traces:
  input   <run>/prerun_crops/seeds.csv  +  <run>/prerun_crops/<candidate_id>.tif
  output  <run>/sachet_prerun/<candidate_id>/  Polygon Metric.csv, Values.csv, contours.csv, RoiSet.zip, params.txt,
                                               reseeds.csv, trace.png
          <run>/sachet_prerun/prerun_summary.csv  (sachet_summary columns + tracked_frames, crop_frames,
                                               tracked_fraction, lost_at_frame, median_step_um, max_step_um)
          <run>/sachet_prerun/prerun_log.json
Mode 'unattended' = no re-seeding, the track ends at the first lost frame (default, as specified);
'unattended_auto_reseed' skips a lost frame and re-seeds at the last good centroid (ends after 10 consecutive losses).
Resumes: candidates whose folder already holds params.txt are only re-summarised unless 'overwrite' is ticked.

Headless (macOS example; the contour plugin jar must be in Fiji.app/plugins or given with --class-path):
  fiji-macos-arm64 --heap 6g -Djava.awt.headless=true -Dsachet.dir=<folder with the SACHET scripts> \
     --run SACHET_2_PreRun_SACHET.py "run_dir='/path/run_Cell2',mode='unattended',only_ids='',overwrite=false"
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

VERSION = "SACHET_2_PreRun_SACHET_v1.1.py 1.1.0 (copy of SACHET_2_PreRun_SACHET.py 1.0.0; loads scripts_v1.1/sachet_run_lib.py -> v1.1 JS)"
run = run_dir.getAbsolutePath()
seeds_csv = os.path.join(run, "prerun_crops", "seeds.csv")
out_root = os.path.join(run, "sachet_prerun")
if not os.path.isfile(seeds_csv):
    IJ.error("SACHET pre-run", "No prerun_crops/seeds.csv in\n" + run + "\nRun SACHET_1_Find_Candidates first.")
    raise SystemExit
ids = [s.strip() for s in only_ids.split(",") if s.strip()] if only_ids else None
L.ensure_dir(out_root)
log = []
t0 = time.time()
rows = L.run_events(scriptService, run, seeds_csv, out_root, "prerun_summary.csv", mode, only_ids=ids,
                    overwrite=overwrite, extra_dirs=[LIBDIR], log=log, prerun=True)
elapsed = time.time() - t0
ok = [r for r in rows if L.fnum(r.get("tracked_fraction"), 0) >= 0.8]
info = dict(script=VERSION, lib=L.LIB_VERSION, date=time.strftime("%Y-%m-%dT%H:%M:%S"), run_dir=run, mode=mode,
            sachet_script=L.find_js([LIBDIR]), imagej=IJ.getFullVersion(), n_events=len(rows),
            n_tracked_ge_80pct=len(ok), runtime_total_s=elapsed,
            runtime_per_event_s=dict((r["event_id"], L.fnum(r.get("runtime_s"))) for r in rows), log=log)
f = open(os.path.join(out_root, "prerun_log.json"), "w")
json.dump(info, f, indent=1)
f.close()
L.add_run_log_key(run, "stage2_prerun", dict((k, v) for k, v in info.items() if k != "log"))
IJ.log("SACHET pre-run finished: %d candidates, %d tracked >= 80%% of their frames, %.1f s" % (len(rows), len(ok), elapsed))
