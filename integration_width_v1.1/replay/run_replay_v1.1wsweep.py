"""replay_v1.1 WIDTH-SWEEP driver (copy of run_replay.py, 12 Oct 2026; configs A5 A10 P5 P10 -> runs/{A,P}_v1.1w{5,10}/; A uses scripts_v1.1w5/w10 JS, P uses scripts/SACHET_replay_seeds.js with interp_wide 5/10). Original docstring:
 unattended (v1.0 pipeline at width 20, v1.1 pipeline at width 2; auto re-seed off/on) and
operator-seed replays (SACHET_replay_seeds.js; per_frame / inject; width 20 and 2) of the Fig. 5 supervised events.
Usage: python run_replay.py [config ...] [--events M004,M005]  (configs: U20 U2 A20 A2 P20 P2 I20 I2 B20 B2). Max 3 Fiji processes."""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
RP = os.path.dirname(os.path.abspath(__file__))
NC = "/Users/xianh/Documents/ManuscriptsAndAbstract/2026_EndosomeMaturationPaper/NatComms_MethodsVersion"
FIJI = "/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64"
JAR = NC + "/Benchmark_deformation/lib/Demo_Plugins-0.1.0-SNAPSHOT.jar"
V10 = NC + "/SACHET_Pipeline/scripts/SACHET_Endosome_Tracking_pipeline.js"
V11 = NC + "/SACHET_Pipeline/scripts/SACHET_Endosome_Tracking_pipeline_v1.1.js"
REPLAY = RP + "/scripts/SACHET_replay_seeds.js"
W5 = NC + "/SACHET_Pipeline/scripts_v1.1w5/SACHET_Endosome_Tracking_pipeline_v1.1w5.js"
W10 = NC + "/SACHET_Pipeline/scripts_v1.1w10/SACHET_Endosome_Tracking_pipeline_v1.1w10.js"
CONF_SWEEP = {"A5": (W5, 5, "unattended", True), "A10": (W10, 10, "unattended", True),
              "P5": (None, 5, "per_frame", True), "P10": (None, 10, "per_frame", True)}
CONF = {  # name: (script, width, mode, auto_reseed)
    "U20": (V10, 20, "unattended", False), "U2": (V11, 2, "unattended", False),
    "A20": (V10, 20, "unattended", True), "A2": (V11, 2, "unattended", True),
    "P20": (REPLAY, 20, "per_frame", True), "P2": (REPLAY, 2, "per_frame", True),
    "I20": (REPLAY, 20, "inject", True), "I2": (REPLAY, 2, "inject", True),
    # B = configuration of the published unattended baseline (sachet/<eid>: mark seed, LINE_LENGTH 13, raw crop, auto re-seed)
    "B20": (V10, 20, "published_unattended", True), "B2": (V11, 2, "published_unattended", True)}
args = sys.argv[1:]; ev = None
if "--events" in args: i = args.index("--events"); ev = args[i + 1].split(","); args = args[:i] + args[i + 2:]
for k, v in CONF_SWEEP.items(): CONF[k] = (REPLAY if v[0] is None else v[0],) + v[1:]
OUTNAME = {"A5": "A_v1.1w5", "A10": "A_v1.1w10", "P5": "P_v1.1w5", "P10": "P_v1.1w10"}
confs = args or list(CONF_SWEEP)
plan = [p for p in csv.DictReader(open(RP + "/replay_plan.csv")) if ev is None or p["event_id"] in ev]
def job(c, p):
    script, w, mode, ar = CONF[c]; e = p["event_id"]; out = f"{RP}/runs/{OUTNAME.get(c, c)}/{e}"
    if os.path.exists(out + "/params.txt"): return f"{c}\t{e}\tskip"
    os.makedirs(out, exist_ok=True)
    if mode == "published_unattended":
        a = (f"stack_path='{p['crop']}',seed_x={p['pub_seed_x']},seed_y={p['pub_seed_y']},seed_frame={p['pub_seed_frame0']},"
             f"line_length={p['pub_line_length']},psf_sigma={p['psf']},num_angles=20,out_dir='{out}',interactive=false,"
             f"event_id='{e}',close_when_done=true")
    else:   # operator conditions: operator's crop (3x3-smoothed copy for M032-M046), operator's first seed, LINE_LENGTH 10
        a = (f"stack_path='{p['track_stack']}',seed_x={p['seed_x']},seed_y={p['seed_y']},seed_frame={int(p['first_frame']) - 1},"
             f"line_length={p['line_length']},psf_sigma={p['psf']},num_angles=20,out_dir='{out}',interactive=false,"
             f"event_id='{e}',close_when_done=true")
    if script == REPLAY:
        sc = f"{RP}/seed_schedules/{e}_{mode}.csv"
        a += (f",auto_reseed=true,max_consecutive_losses=100000,interp_wide={w},seed_csv='{sc}',replay_mode='{mode}',"
              f"last_frame={p['last_frame']},measure_path='{p['measure_stack']}'")
    else:
        a += f",auto_reseed={'true' if ar else 'false'},max_consecutive_losses=10"
    t0 = time.time()
    r = subprocess.run([FIJI, "--heap", "4g", "-Djava.awt.headless=true", "--class-path", JAR, "--run", script, a],
                       capture_output=True, text=True, timeout=900)
    open(out + "/console.log", "w").write("ARGS " + a + "\n" + r.stdout + r.stderr)
    return f"{c}\t{e}\trc={r.returncode}\t{time.time() - t0:.1f}s\tparams={os.path.exists(out + '/params.txt')}"
jobs = [(c, p) for c in confs for p in plan]
with ThreadPoolExecutor(int(os.environ.get("NPROC", "3"))) as ex, open(RP + "/run_log_v1.1wsweep.txt", "a") as log:
    for s in ex.map(lambda cp: job(*cp), jobs): log.write(s + "\n"); log.flush(); print(s, flush=True)
