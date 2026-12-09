"""Score the pilot runs (out_w20 vs out_w2) against the benchmark ground truth, with the metrics of SACHET_benchmark/score_sachet.py
(arctangent fits, centre error vs true centre, radius bias) plus re-seed count from reseeds.csv."""
import os, sys, numpy as np, pandas as pd
RT = "/Users/xianh/Documents/ManuscriptsAndAbstract/2026_EndosomeMaturationPaper"; BM = RT + "/SACHET_benchmark"
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(BM + "/score_sachet.py").read()                      # reuse the benchmark's own fit functions verbatim
ns = {"np": np}; exec("from scipy.optimize import curve_fit\n" + src[src.index("def atan_model"):src.index("def pick")], ns)
fit_atan = ns["fit_atan"]
man = pd.read_csv(BM + "/manifest.csv")
rows = []
for w in sorted({int(d[5:]) for d in os.listdir(HERE) if d.startswith('out_w')}, reverse=True):
    for _, m in man.iterrows():
        d = f"{HERE}/out_w{w}/{m['name']}"
        if not os.path.exists(d + "/Values.csv"): continue
        V = pd.read_csv(d + "/Values.csv"); P = pd.read_csv(d + "/Polygon Metric.csv")
        tr = pd.read_csv(BM + "/" + m["truth"]).set_index("frame")
        fr = V.frame_number.values; t = (fr - 1) * m["dt_s"]
        cx = ["X Centroid-Hull"]; cy = ["Y Centroid-Hull"]; rc = ["Median Radius-Hull"]   # what the pipeline reports and re-seeds from
        Pf = P.set_index(P.columns[1]) if len(P.columns) > 1 else P
        cerr = np.full(len(fr), np.nan); rerr = np.full(len(fr), np.nan)
        if cx and cy:
            pp = P.copy(); pp["_f"] = pd.to_numeric(P.iloc[:, 1], errors="coerce"); pp = pp.drop_duplicates("_f", keep="last").set_index("_f").reindex(fr)
            cerr = np.hypot(pp[cx[0]].values - tr.reindex(fr).cx_px.values, pp[cy[0]].values - tr.reindex(fr).cy_px.values)
            if rc: rerr = pp[rc[0]].values - tr.reindex(fr).radius_px.values
        f1 = fit_atan(t, V.Red.values, -1); f2 = fit_atan(t, V.Green.values, +1)
        rs = pd.read_csv(d + "/reseeds.csv") if os.path.exists(d + "/reseeds.csv") and os.path.getsize(d + "/reseeds.csv") > 0 else pd.DataFrame()
        rows.append(dict(width=w, name=m["name"], series=m["name"][0], ok=True, radius_px=m["radius_px"], snr=m["snr"],
            frames_measured=len(fr), frames_total=int(m["T"]), reseeds=len(rs),
            centre_err_med_nm=np.nanmedian(cerr) * m["pixel_um"] * 1000, centre_err_p95_nm=np.nanpercentile(cerr, 95) * m["pixel_um"] * 1000 if np.isfinite(cerr).any() else np.nan,
            off2px_frames=int(np.nansum(cerr > 2)), radius_bias_px=np.nanmedian(rerr),
            tau1_err_s=(f1.get("tau", np.nan) - m["tau1_s"]), tau2_err_s=(f2.get("tau", np.nan) - m["tau2_s"]),
            lag_err_s=(f2.get("t0", np.nan) - f1.get("t0", np.nan)) - m["lag_s"],
            corr1=np.corrcoef(V.Red.values, tr.reindex(fr).ch1_ring_mean_noisefree.values)[0, 1],
            corr2=np.corrcoef(V.Green.values, tr.reindex(fr).ch2_ring_mean_noisefree.values)[0, 1]))
S = pd.DataFrame(rows); S.to_csv(HERE + "/pilot_scores.csv", index=False)
