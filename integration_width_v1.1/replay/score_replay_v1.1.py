"""Score the replay_v1.1 runs of the Fig. 5 supervised events (run after run_replay.py).
Writes: scores_unattended_v1.1.csv (step 1), scores_supervised_replay_v1.1.csv (analyse() output per config),
events_v1.1.csv (one row per Supplementary Data 2 run: published / P20 / P2 / I2 / I20 values + step-1 metrics),
summary_v1.1.json (headline numbers), cards/<config>/<eid>_manual_correction.png (cards from analyse_manual_event_v1.1.py).
Configs: U = unattended no re-seed, A = unattended auto re-seed (operator's first seed, operator's crop, LINE_LENGTH 10),
B = published unattended configuration (mark seed, LINE_LENGTH 13, raw crop, auto re-seed; B20 = published sachet/<eid>),
P = per-frame replay of the operator's logged seeds (Polygon Metric X/Y), I = inject replay (own hull-centroid chain, operator
seeds injected only where the logged seed differs from the previous frame's hull centroid); suffix = INTERPOLATION_WIDE."""
import os, re, json, glob, shutil, warnings, importlib.util
import numpy as np, pandas as pd, roifile, matplotlib
matplotlib.use("Agg")
from scipy.optimize import curve_fit
from scipy.stats import wilcoxon, spearmanr

RP = os.path.dirname(os.path.abspath(__file__))
O4 = os.path.dirname(RP); EM = O4 + "/events_manual"; AI = RP + "/analysis_input"
PX = 0.11; DT = 10.0395
L = pd.read_csv(EM + "/manual_correction_log.csv").set_index("event_id")
seeds = pd.read_csv(EM + "/seeds.csv").set_index("event_id")
plan = pd.read_csv(RP + "/replay_plan.csv").set_index("event_id")
SD2 = list(plan.index); E39 = [e for e in SD2 if e != "M006"]
SMOOTH = set(f"M0{i}" for i in range(32, 47))
# published curation reproduced as explicit rules (checked: reproduces 12/39 Rab5 fits and the 3/3 Rab7 ordering on the operator data)
OP_EXCL = {"M016": "operator: crowded/noisy", "M017": "operator not confident", "M018": "operator not confident", "M024": "operator rejects track"}
FRAME_LIMIT = {"M023": 25, "M038": 42}

def rab5(t, off, A, t0, tau): return off + A * (0.5 - np.arctan((t - t0) / tau) / np.pi)
def rab7(t, off, A, t0, tau): return off + A * (0.5 + np.arctan((t - t0) / tau) / np.pi)
def fit(fn, t, y):   # identical to analyse_manual_event.py
    p0 = [y.min(), y.max() - y.min(), t[len(t) // 2], 30]
    p, cv = curve_fit(fn, t, y, p0=p0, bounds=([-np.inf, 0, t.min() - 200, 3], [np.inf, np.inf, t.max() + 200, 2000]), maxfev=20000)
    r2 = 1 - np.sum((y - fn(t, *p)) ** 2) / np.sum((y - y.mean()) ** 2); return p, np.sqrt(np.diag(cv)), r2
def fit_event(iv, e):
    iv = iv.drop_duplicates("frame_number", keep="last").sort_values("frame_number")
    if e in FRAME_LIMIT: iv = iv[iv.frame_number <= FRAME_LIMIT[e]]
    iv = iv[iv.Red > 0]
    t = (iv.frame_number.values - 1) * DT; r5 = fit(rab5, t, iv.Red.values); r7 = fit(rab7, t, iv.Green.values)
    return dict(n=len(iv), tmin=t.min(), tmax=t.max(), t0_5=r5[0][2], t0_5se=r5[1][2], tau5=r5[0][3], tau5se=r5[1][3], R2_5=r5[2],
                t0_7=r7[0][2], t0_7se=r7[1][2], tau7=r7[0][3], R2_7=r7[2], amp7=r7[0][1] / max(r7[0][0], 1e-9))
def rab5_defined(f, e):
    return (e not in OP_EXCL) and f["R2_5"] >= 0.70 and f["tau5"] < 1999 and f["t0_5"] >= f["tmin"] + 2 * DT and f["t0_5"] <= f["tmax"]
def rab7_defined(f, e):
    return (e not in OP_EXCL) and f["R2_7"] >= 0.25 and f["tmin"] <= f["t0_7"] <= f["tmax"] and f["t0_7se"] <= 50
def rec(e, t): return t + seeds.loc[e, "crop_f0"] * DT     # crop time -> recording time

def find(e, pat):
    h = sorted(glob.glob(f"{EM}/{e}*{pat}")); return h[0] if h else None
def op_values(e):
    rv = f"{EM}/raw_remeasured_values/{e}_rawValues.csv"
    return pd.read_csv(rv) if os.path.exists(rv) else pd.read_csv(find(e, "Values.csv"))
def op_cen(e):
    pm = find(e, "Polygon Metric.csv")
    if pm:
        p = pd.read_csv(pm).drop_duplicates("frame", keep="last").set_index("frame")
        return p[["X Centroid-Hull", "Y Centroid-Hull"]].set_axis(["x", "y"], axis=1)
    rp = next(f"{EM}/{x}" for x in sorted(os.listdir(EM)) if x.startswith(e) and x.lower().endswith(".zip") and "roi" in x.lower())
    per = {}
    for r in roifile.roiread(rp):
        per.setdefault(int(r.t_position or int(r.name.split("-")[0])), []).append(r)
    rows = []
    for f, rs in sorted(per.items()):
        c = rs[2].coordinates(); x, y = c[:, 0], c[:, 1]; x1, y1 = np.roll(x, -1), np.roll(y, -1); cr = x * y1 - x1 * y; A = cr.sum() / 2
        rows.append((f, ((x + x1) * cr).sum() / (6 * A), ((y + y1) * cr).sum() / (6 * A)))
    return pd.DataFrame(rows, columns=["frame", "x", "y"]).set_index("frame")
def run_dir(c, e): return f"{O4}/sachet/{e}" if c == "B20" else f"{RP}/runs/{c}/{e}"
def run_pm(c, e):
    p = run_dir(c, e) + "/Polygon Metric.csv"
    return pd.read_csv(p).drop_duplicates("frame", keep="last").set_index("frame") if os.path.exists(p) else None
def cen(pm): return pm[["X Centroid-Hull", "Y Centroid-Hull"]].set_axis(["x", "y"], axis=1)
def params(c, e):
    t = open(run_dir(c, e) + "/params.txt").read(); g = lambda k: re.search(rf"^{k} = (.*?)(\s+#.*)?$", t, re.M).group(1).strip()
    sk = g("auto_skipped_frames0")
    return dict(lost_at0=int(g("lost_at_frame0")), wide=int(g("INTERPOLATION_WIDE")), ll=int(g("LINE_LENGTH")), skipped=[int(x) for x in sk.split()] if sk else [])
def off_stats(ref, c_run):
    j = ref.join(c_run, rsuffix="_r", how="inner"); d = np.hypot(j.x - j.x_r, j.y - j.y_r) * PX; off = d > 0.5
    return len(j), int(off.sum()), int(((~off.shift(1, fill_value=False)) & off).sum())

# ------------------------------------------------------------------ step 1: unattended replays
S1 = []
for e in SD2:
    p = plan.loc[e]; nop = int(p.n_op_frames); ref = op_cen(e)
    r = dict(event_id=e, op_frames=nop, op_reclicks=int(p.reclicks_logged), op_reclicks_per100=100 * p.reclicks_logged / nop)
    for c in ["U20", "U2", "A20", "A2"]:
        pr = params(c, e); pm = run_pm(c, e)
        n, off, tr = (0, 0, 0) if pm is None else off_stats(ref, cen(pm[pm.index <= int(p.last_frame)]))
        lost = [f for f in pr["skipped"] if f + 1 <= int(p.last_frame)]
        r[f"{c}_wide"] = pr["wide"]; r[f"{c}_line_length"] = pr["ll"]; r[f"{c}_frames_tracked"] = n
        r[f"{c}_first_loss_frame"] = pr["lost_at0"] + 1 if 0 <= pr["lost_at0"] < int(p.last_frame) else np.nan
        if c.startswith("A"):
            r[f"{c}_auto_losses"] = len(lost); r[f"{c}_auto_losses_per100"] = 100 * len(lost) / nop; r[f"{c}_ended_early"] = int(n + len(lost) < nop)
        r[f"{c}_off_gt0p5um_vs_published_supervised"] = off; r[f"{c}_frames_compared"] = n
        r[f"{c}_departures_per100"] = 100 * tr / nop; r[f"{c}_on_target_frac"] = (n - off) / nop
    for c in ["B20", "B2"]:
        pr = params(c, e); n_st = int(re.search(r"n_frames_stack = (\d+)", open(run_dir(c, e) + "/params.txt").read()).group(1))
        r[f"{c}_auto_losses_per100_stack"] = 100 * len(pr["skipped"]) / n_st
    S1.append(r)
S1 = pd.DataFrame(S1); S1.to_csv(RP + "/scores_unattended_v1.1.csv", index=False)

# ------------------------------------------------------------------ step 2: stage replays for the path-only analysis copy and run it
CONFS = ["P2", "I2", "P20", "I20"]
for c in CONFS:
    em = f"{AI}/{c}/events_manual"; sd = f"{AI}/{c}/sachet"; os.makedirs(em, exist_ok=True); os.makedirs(sd, exist_ok=True)
    shutil.copy(EM + "/seeds.csv", em + "/seeds.csv")
    for e in SD2:
        d = run_dir(c, e)
        for s_, dst in (("Values.csv", f"{e}Values.csv"), ("Polygon Metric.csv", f"{e}Polygon Metric.csv"), ("RoiSet.zip", f"{e}RoiSet.zip")):
            if os.path.lexists(f"{em}/{dst}"): os.remove(f"{em}/{dst}")
            if e in FRAME_LIMIT and s_ != "RoiSet.zip":   # published scope: M023 frames 1-25, M038 frames 1-42
                df = pd.read_csv(f"{d}/{s_}"); col = "frame_number" if s_ == "Values.csv" else "frame"
                df[df[col] <= FRAME_LIMIT[e]].to_csv(f"{em}/{dst}", index=False)
            else:
                os.symlink(f"{d}/{s_}", f"{em}/{dst}")
        cf = seeds.loc[e, "crop_file"]
        if not os.path.lexists(f"{em}/{cf}"): os.symlink(f"{EM}/{cf}", f"{em}/{cf}")
        base = run_dir("B2" if c in ("P2", "I2") else "B20", e)
        if os.path.lexists(f"{sd}/{e}"): os.remove(f"{sd}/{e}")
        os.symlink(base, f"{sd}/{e}")
res = {}
for c in CONFS:
    os.environ["SACHET_REPLAY_ROOT"] = f"{AI}/{c}"
    spec = importlib.util.spec_from_file_location(f"ame_{c}", RP + "/analyse_manual_event_v1.1.py"); mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    cd = f"{RP}/cards/{c}"; os.makedirs(cd, exist_ok=True); cwd = os.getcwd(); os.chdir(cd); out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for e in SD2:
            S = mod.analyse(e, dict(tile=L.loc[e, "tile"], confidence=int(L.loc[e, "confidence"])),
                            dict(reclicks=int(L.loc[e, "reclicks"]), correction_time_s=L.loc[e, "correction_time_s"]))
            S["config"] = c; out.append(S)
    os.chdir(cwd); res[c] = pd.DataFrame(out).set_index("event_id")
pd.concat(res.values()).reset_index().to_csv(RP + "/scores_supervised_replay_v1.1.csv", index=False)

# ------------------------------------------------------------------ per-event table
def staged_values(c, e): return pd.read_csv(f"{AI}/{c}/events_manual/{e}Values.csv")
fits = {c: {e: fit_event(staged_values(c, e), e) for e in SD2} for c in CONFS}
fits["pub"] = {e: fit_event(op_values(e), e) for e in SD2}
ev = []
for e in SD2:
    r = dict(event_id=e, tile=L.loc[e, "tile"], confidence=int(L.loc[e, "confidence"]), op_reclicks=int(L.loc[e, "reclicks"]),
             op_frames=int(plan.loc[e, "n_op_frames"]), seed_source=plan.loc[e, "seed_source"],
             tracked_on="3x3-smoothed crop, intensities on raw crop" if e in SMOOTH else "raw crop", operator_exclusion=OP_EXCL.get(e, ""))
    for c in ["pub", "P20", "P2", "I2", "I20"]:
        f = fits[c][e]; d5 = rab5_defined(f, e); d7 = rab7_defined(f, e)
        r.update({f"{c}_rab5_t0_s": rec(e, f["t0_5"]), f"{c}_rab5_t0_se": f["t0_5se"], f"{c}_rab5_tau_s": f["tau5"], f"{c}_rab5_tau_se": f["tau5se"],
                  f"{c}_rab5_R2": f["R2_5"], f"{c}_rab7_t0_s": rec(e, f["t0_7"]), f"{c}_rab7_t0_se": f["t0_7se"], f"{c}_rab7_tau_s": f["tau7"],
                  f"{c}_rab7_R2": f["R2_7"], f"{c}_rab7_amp_rel": f["amp7"], f"{c}_rab5_defined": d5, f"{c}_rab7_defined": d7,
                  f"{c}_lag_s": (f["t0_7"] - f["t0_5"]) if (d5 and d7) else np.nan})
        if c == "pub":
            for k in ["frames_with_contour", "median_step_um", "max_step_um", "net_disp_um", "median_radius_um", "auto_frames_off_gt_0p5um", "auto_frames_compared"]:
                r[f"pub_{k}"] = L.loc[e, k]
        else:
            S = res[c].loc[e]
            for k in ["frames_with_contour", "median_step_um", "max_step_um", "net_disp_um", "median_radius_um", "median_circularity", "auto_frames_off_gt_0p5um", "auto_frames_compared"]:
                r[f"{c}_{k}"] = S[k]
            pm = run_pm(c, e); lim = FRAME_LIMIT.get(e, 10 ** 6); ref = op_cen(e)
            n, off, _ = off_stats(ref[ref.index <= lim], cen(pm[pm.index <= lim]))
            r[f"{c}_frames_gt0p5um_from_published_supervised"] = off; r[f"{c}_frames_vs_published_supervised"] = n
            r[f"{c}_failed_frames"] = len(params(c, e)["skipped"])
    ev.append(r)
EV = pd.DataFrame(ev).merge(S1.drop(columns=["op_frames", "op_reclicks"]), on="event_id")
EV.to_csv(RP + "/events_v1.1.csv", index=False)
EVi = EV.set_index("event_id")

# ------------------------------------------------------------------ headline numbers
def centres_full(e, pm):
    s = seeds.loc[e]; c = cen(pm).copy(); c.index = c.index + int(s.crop_f0); c["x"] += s.crop_x0; c["y"] += s.crop_y0; return c
def sup_pm(c, e):
    if c == "pub":
        o = op_cen(e); return o.set_axis(["X Centroid-Hull", "Y Centroid-Hull"], axis=1)
    return run_pm(c, e)
def vals(c, e): return (op_values(e) if c == "pub" else staged_values(c, e)).drop_duplicates("frame_number", keep="last").set_index("frame_number")
def summary(c):
    d5 = [e for e in E39 if EVi.loc[e, f"{c}_rab5_defined"]]; d7 = [e for e in E39 if EVi.loc[e, f"{c}_rab7_defined"]]
    both = [e for e in d5 if e in d7]
    out = dict(n_rab5=len(d5), rab5_set=d5, rab5_R2_min=min(EVi.loc[d5, f"{c}_rab5_R2"]), rab5_R2_max=max(EVi.loc[d5, f"{c}_rab5_R2"]),
               rab7_defined=d7, rab7_before=[e for e in both if EVi.loc[e, f"{c}_lag_s"] < 0], rab7_after=[e for e in both if EVi.loc[e, f"{c}_lag_s"] > 0])
    amp = [EVi.loc[e, f"{c}_rab7_amp_rel"] for e in d7]
    out.update(rab7_gain_pct_min=100 * min(amp), rab7_gain_pct_max=100 * max(amp))
    pct = 100 * EVi.loc[E39, f"{c}_auto_frames_off_gt_0p5um"] / EVi.loc[E39, f"{c}_auto_frames_compared"]
    out.update(unsup_off_median_pct=pct.median(), unsup_off_min=pct.min(), unsup_off_max=pct.max(), unsup_held_throughout=int((pct == 0).sum()),
               radius_min_um=EVi.loc[E39, f"{c}_median_radius_um"].min(), radius_max_um=EVi.loc[E39, f"{c}_median_radius_um"].max(),
               step_median_min_um=EVi.loc[E39, f"{c}_median_step_um"].min(), step_median_max_um=EVi.loc[E39, f"{c}_median_step_um"].max(),
               step_max_um=EVi.loc[E39, f"{c}_max_step_um"].max())
    p5, p6 = sup_pm(c, "M005"), sup_pm(c, "M006"); j = centres_full("M005", p5).join(centres_full("M006", p6), rsuffix="6", how="inner")
    jj = pd.concat([vals(c, "M005").Red, vals(c, "M006").Red], axis=1, join="inner").dropna()
    if c == "pub":   # published trace correlation: frames with a contour in both runs
        jj = jj[jj.index.isin(j.index)]
    out.update(M005_M006_centres_apart_median_um=float(np.median(np.hypot(j.x - j.x6, j.y - j.y6) * PX)), M005_M006_trace_r=float(np.corrcoef(jj.iloc[:, 0], jj.iloc[:, 1])[0, 1]))
    for e in ["M004", "M005", "M006", "M007"]:
        f = fits[c][e]; out.update({f"{e}_rab5_t0": rec(e, f["t0_5"]), f"{e}_rab5_t0_se": f["t0_5se"], f"{e}_rab5_tau": f["tau5"], f"{e}_rab5_tau_se": f["tau5se"],
                                    f"{e}_rab5_R2": f["R2_5"], f"{e}_rab7_t0": rec(e, f["t0_7"]), f"{e}_rab7_t0_se": f["t0_7se"], f"{e}_rab7_tau": f["tau7"],
                                    f"{e}_rab7_R2": f["R2_7"], f"{e}_dt0": f["t0_7"] - f["t0_5"], f"{e}_rab7_defined": bool(EVi.loc[e, f"{c}_rab7_defined"])})
        sp = sup_pm(c, e); cc = cen(sp).sort_index(); stp = np.hypot(*cc.diff().values.T) * PX
        if c != "pub": out[f"{e}_radius_um"] = float(EVi.loc[e, f"{c}_median_radius_um"])
        out[f"{e}_net_um"] = float(np.hypot(*(cc.iloc[-1] - cc.iloc[0]))) * PX; out[f"{e}_max_step_um"] = float(np.nanmax(stp))
        a = cen(run_pm("B20" if c in ("pub", "P20", "I20") else "B2", e)); jj2 = cc.join(a, rsuffix="_a", how="inner"); sep = np.hypot(jj2.x - jj2.x_a, jj2.y - jj2.y_a) * PX
        fo = jj2.index[sep > 0.5].min(); aft = sep[sep.index >= fo]
        out.update({f"{e}_unsup_first_off_s": (fo - 1) * DT, f"{e}_unsup_after_min_um": aft.min(), f"{e}_unsup_after_max_um": aft.max()})
    return out
SUM = {c: summary(c) for c in ["pub", "P20", "P2", "I2", "I20"]}
s = S1.set_index("event_id").loc[E39]
SUM["step1"] = dict(A20_losses_per100_median=s.A20_auto_losses_per100.median(), A2_losses_per100_median=s.A2_auto_losses_per100.median(),
                    A_losses_wilcoxon_p=float(wilcoxon(s.A20_auto_losses_per100, s.A2_auto_losses_per100).pvalue),
                    n_A2_more_losses=int((s.A2_auto_losses_per100 > s.A20_auto_losses_per100).sum()), n_A2_fewer_losses=int((s.A2_auto_losses_per100 < s.A20_auto_losses_per100).sum()),
                    A20_on_target_median=s.A20_on_target_frac.median(), A2_on_target_median=s.A2_on_target_frac.median(),
                    A_on_target_wilcoxon_p=float(wilcoxon(s.A20_on_target_frac, s.A2_on_target_frac).pvalue),
                    A20_departures_per100_median=s.A20_departures_per100.median(), A2_departures_per100_median=s.A2_departures_per100.median(),
                    U20_frames_before_first_loss_median=s.U20_frames_tracked.median(), U2_frames_before_first_loss_median=s.U2_frames_tracked.median(),
                    U20_full_track=int((s.U20_frames_tracked >= s.op_frames).sum()), U2_full_track=int((s.U2_frames_tracked >= s.op_frames).sum()),
                    op_reclicks_per100_median=s.op_reclicks_per100.median(),
                    spearman_reclicks_vs_A20_losses=float(spearmanr(s.op_reclicks_per100, s.A20_auto_losses_per100)[0]),
                    spearman_reclicks_vs_A2_losses=float(spearmanr(s.op_reclicks_per100, s.A2_auto_losses_per100)[0]),
                    B20_losses_per100_median=s.B20_auto_losses_per100_stack.median(), B2_losses_per100_median=s.B2_auto_losses_per100_stack.median(),
                    P20_failed_frames=int(EVi.loc[E39, "P20_failed_frames"].sum()), P2_failed_frames=int(EVi.loc[E39, "P2_failed_frames"].sum()),
                    I2_failed_frames=int(EVi.loc[E39, "I2_failed_frames"].sum()), operator_frames=int(EVi.loc[E39, "op_frames"].sum()),
                    I2_events_with_frames_gt0p5um_from_published_supervised=int((EVi.loc[E39, "I2_frames_gt0p5um_from_published_supervised"] > 0).sum()),
                    P2_events_with_frames_gt0p5um_from_published_supervised=int((EVi.loc[E39, "P2_frames_gt0p5um_from_published_supervised"] > 0).sum()))
json.dump(SUM, open(RP + "/summary_v1.1.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps(SUM["step1"], indent=1, default=str))
