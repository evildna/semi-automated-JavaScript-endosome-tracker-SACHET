"""Pilot: SACHET with INTERPOLATION_WIDE = 20 (as published) vs 2 on every synthetic ground-truth stack of SACHET_benchmark.
Unattended, auto re-seed at the last centroid on loss (same for both widths). Outputs: out_w<W>/<name>/ (Values.csv, contours.csv,
reseeds.csv, Polygon Metric.csv). Fiji headless as in SACHET_Pipeline/test/integration/fiji_run.sh."""
import csv, os, subprocess, sys, time
RT = "/Users/xianh/Documents/ManuscriptsAndAbstract/2026_EndosomeMaturationPaper"
HERE = RT + "/NatComms_MethodsVersion/Pilot_linewidth_2026-10-11"
BM = RT + "/SACHET_benchmark"
FIJI = "/Applications/Fiji/Fiji.app/Contents/MacOS/fiji-macos-arm64"
JAR = RT + "/NatComms_MethodsVersion/Benchmark_deformation/lib/Demo_Plugins-0.1.0-SNAPSHOT.jar"
SCRIPT = HERE + "/scripts/SACHET_pilot_wide.js"
man = list(csv.DictReader(open(BM + "/manifest.csv")))
if os.environ.get("SUBSET"): man = [m for m in man if m["name"] in os.environ["SUBSET"].split(",")]
widths = [int(w) for w in (sys.argv[1:] or ["20", "2"])]
log = open(HERE + "/run_log.txt", "a")
for w in widths:
    for m in man:
        out = f"{HERE}/out_w{w}/{m['name']}"
        if os.path.exists(out + "/Values.csv"): continue
        os.makedirs(out, exist_ok=True)
        args = (f"stack_path='{BM}/{m['file']}',seed_x={m['seed_x']},seed_y={m['seed_y']},seed_frame=0,"
                f"line_length={m['suggested_LINE_LENGTH_px']},psf_sigma={m['psf_sigma_px']},num_angles=20,interp_wide={w},"
                f"out_dir='{out}',interactive=false,auto_reseed=true,max_consecutive_losses=10,event_id='{m['name']}',close_when_done=true")
        t0 = time.time()
        r = subprocess.run([FIJI, "--heap", "4g", "-Djava.awt.headless=true", "--class-path", JAR, "--run", SCRIPT, args],
                           capture_output=True, text=True, timeout=600)
        open(out + "/console.log", "w").write(r.stdout + r.stderr)
        log.write(f"w={w}\t{m['name']}\trc={r.returncode}\t{time.time()-t0:.1f}s\tvalues={os.path.exists(out + '/Values.csv')}\n"); log.flush()
log.write("DONE\n"); log.close()
