"""Width-2 stability test with an isotropic Gaussian prefilter of the DETECTION image only (12 Oct 2026).
Same settings as run_replay.py (operator crop, operator's first seed / per-frame seeds, LINE_LENGTH and PSF from replay_plan.csv),
but the contour is fitted on crops_gauss_v1.1/<event>_g<sigma>.tif; intensities are measured on the unfiltered crop (P mode).
Configs: A2g1 A2g15 (unattended, auto re-seed, v1.1 pipeline), P2g1 P2g15 (per-frame operator seeds, replay script, width 2)."""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
RP = os.path.dirname(os.path.abspath(__file__))
NC = "/Users/xianh/Documents/ManuscriptsAndAbstract/2026_EndosomeMaturationPaper/NatComms_MethodsVersion"
FIJI = "/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64"
JAR = NC + "/Benchmark_deformation/lib/Demo_Plugins-0.1.0-SNAPSHOT.jar"
V11 = NC + "/SACHET_Pipeline/scripts/SACHET_Endosome_Tracking_pipeline_v1.1.js"
REPLAY = RP + "/scripts/SACHET_replay_seeds.js"
CONF = {"A2g1": ("A", "1p0"), "A2g15": ("A", "1p5"), "P2g1": ("P", "1p0"), "P2g15": ("P", "1p5")}
confs = sys.argv[1:] or list(CONF)
plan = list(csv.DictReader(open(RP + "/replay_plan.csv")))
def job(c, p):
    kind, sg = CONF[c]; e = p["event_id"]; out = f"{RP}/runs/{c}_v1.1/{e}"
    if os.path.exists(out + "/params.txt"): return f"{c}\t{e}\tskip"
    os.makedirs(out, exist_ok=True); g = f"{RP}/crops_gauss_v1.1/{e}_g{sg}.tif"
    a = (f"stack_path='{g}',seed_x={p['seed_x']},seed_y={p['seed_y']},seed_frame={int(p['first_frame']) - 1},"
         f"line_length={p['line_length']},psf_sigma={p['psf']},num_angles=20,out_dir='{out}',interactive=false,event_id='{e}',close_when_done=true")
    if kind == "A":
        script = V11; a += ",auto_reseed=true,max_consecutive_losses=10"
    else:
        script = REPLAY; meas = p["measure_stack"] or p["crop"]
        a += (f",auto_reseed=true,max_consecutive_losses=100000,interp_wide=2,seed_csv='{RP}/seed_schedules/{e}_per_frame.csv',"
              f"replay_mode='per_frame',last_frame={p['last_frame']},measure_path='{meas}'")
    t0 = time.time()
    r = subprocess.run([FIJI, "--heap", "4g", "-Djava.awt.headless=true", "--class-path", JAR, "--run", script, a], capture_output=True, text=True, timeout=900)
    open(out + "/console.log", "w").write("ARGS " + a + "\n" + r.stdout + r.stderr)
    return f"{c}\t{e}\trc={r.returncode}\t{time.time() - t0:.1f}s\tparams={os.path.exists(out + '/params.txt')}"
with ThreadPoolExecutor(3) as ex, open(RP + "/run_log_v1.1_gauss.txt", "a") as log:
    for s in ex.map(lambda cp: job(*cp), [(c, p) for c in confs for p in plan]): log.write(s + "\n"); log.flush()
