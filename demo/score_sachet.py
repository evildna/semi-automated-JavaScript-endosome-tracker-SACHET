"""Score SACHET output against the synthetic ground truth.

Usage:  python score_sachet.py [folder]
Expects, for each stack in manifest.json, a file <name>_sachet.csv = the "Polygon Metric" table saved from Fiji
(File > Save As on the table). Missing files are skipped. Column names are matched loosely:
  frame      : column containing 'frame' (or the 2nd column of the Polygon Metric table)
  centre     : columns containing 'X'/'Y' together with 'cent' or 'centroid' (optional)
  radius     : column containing 'radius' (optional)
  intensity  : 'AVG Intensity-Red' (channel 1, Rab5-like) and 'AVG Intensity-Green' (channel 2, Rab7-like)
Outputs: benchmark_scores.csv (one row per stack) and benchmark_figure.png.
"""
import sys, os, json, re
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

folder = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
man = json.load(open(os.path.join(folder, "manifest.json")))

def atan_model(t, A, t0, tau, off, sign):
    return off + A * (0.5 + sign * np.arctan((t - t0) / tau) / np.pi)

def fit_atan(t, y, sign):
    y = np.asarray(y, float); t = np.asarray(t, float); ok = np.isfinite(y); t, y = t[ok], y[ok]
    if len(y) < 8: return dict(A=np.nan, t0=np.nan, tau=np.nan, off=np.nan, r2=np.nan)
    A0 = (y.max() - y.min()); p0 = [A0, t[np.argmin(np.abs(y - (y.max() + y.min()) / 2))], (t[-1] - t[0]) / 10, y.min()]
    try:
        p, _ = curve_fit(lambda tt, A, t0, tau, off: atan_model(tt, A, t0, tau, off, sign), t, y, p0=p0,
                         bounds=([0, t[0] - (t[-1] - t[0]), 0.5, -np.inf], [np.inf, t[-1] + (t[-1] - t[0]), 10 * (t[-1] - t[0]), np.inf]), maxfev=20000)
        res = y - atan_model(t, *p, sign); r2 = 1 - res.var() / y.var()
        return dict(A=p[0], t0=p[1], tau=p[2], off=p[3], r2=r2)
    except Exception:
        return dict(A=np.nan, t0=np.nan, tau=np.nan, off=np.nan, r2=np.nan)

def pick(cols, *needles, exclude=()):
    for c in cols:
        lc = c.lower()
        if all(n.lower() in lc for n in needles) and not any(e.lower() in lc for e in exclude): return c
    return None

rows = []
for m in man:
    fn = os.path.join(folder, m["name"] + "_sachet.csv")
    if not os.path.exists(fn): continue
    df = pd.read_csv(fn); cols = list(df.columns)
    fcol = pick(cols, "frame") or cols[1]
    frame = pd.to_numeric(df[fcol], errors="coerce").values
    truth = pd.read_csv(os.path.join(folder, m["truth"])).set_index("frame")
    tr = truth.reindex(frame)
    t = (frame - 1) * m["dt_s"]
    red = pick(cols, "intensity", "red") or pick(cols, "red"); green = pick(cols, "intensity", "green") or pick(cols, "green")
    f1 = fit_atan(t, df[red].values, -1) if red else {}; f2 = fit_atan(t, df[green].values, +1) if green else {}
    # truth fits of the noise-free ring mean (what an ideal tracker would measure)
    tt = (truth.index.values - 1) * m["dt_s"]
    g1 = fit_atan(tt, truth.ch1_ring_mean_noisefree.values, -1); g2 = fit_atan(tt, truth.ch2_ring_mean_noisefree.values, +1)
    xcol = pick(cols, "x", "cent") or pick(cols, "centroid x") or pick(cols, "xm") or pick(cols, "x", exclude=("max", "min", "bx"))
    ycol = pick(cols, "y", "cent") or pick(cols, "centroid y") or pick(cols, "ym") or pick(cols, "y", exclude=("max", "min", "by"))
    rcol = pick(cols, "radius")
    cerr = np.hypot(df[xcol].values - tr.cx_px.values, df[ycol].values - tr.cy_px.values) if xcol and ycol else np.full(len(df), np.nan)
    rerr = (df[rcol].values - tr.radius_px.values) if rcol else np.full(len(df), np.nan)
    # intensity fidelity: correlation and linear-fit residual vs noise-free ring mean
    corr1 = np.corrcoef(df[red].values, tr.ch1_ring_mean_noisefree.values)[0, 1] if red else np.nan
    corr2 = np.corrcoef(df[green].values, tr.ch2_ring_mean_noisefree.values)[0, 1] if green else np.nan
    rows.append(dict(name=m["name"], series=m["name"][0], snr=m["snr"], radius_px=m["radius_px"], step_px=m["step_px"], dt_s=m["dt_s"],
        frames_tracked=len(df), frames_total=m["T"], completion=len(df) / m["T"],
        centre_err_median_px=np.nanmedian(cerr), centre_err_p95_px=np.nanpercentile(cerr, 95) if np.isfinite(cerr).any() else np.nan,
        centre_err_median_nm=np.nanmedian(cerr) * m["pixel_um"] * 1000,
        radius_bias_px=np.nanmedian(rerr), radius_sd_px=np.nanstd(rerr),
        tau1_true=m["tau1_s"], tau1_fit=f1.get("tau"), tau1_ideal=g1["tau"], tau2_true=m["tau2_s"], tau2_fit=f2.get("tau"), tau2_ideal=g2["tau"],
        t0_1_true=m["t0_ch1_s"], t0_1_fit=f1.get("t0"), t0_2_true=m["t0_ch2_s"], t0_2_fit=f2.get("t0"),
        lag_true=m["lag_s"], lag_fit=(f2.get("t0", np.nan) - f1.get("t0", np.nan)), lag_ideal=g2["t0"] - g1["t0"],
        r2_ch1=f1.get("r2"), r2_ch2=f2.get("r2"), intensity_corr_ch1=corr1, intensity_corr_ch2=corr2))

if not rows:
    print("No <name>_sachet.csv files found in", folder); sys.exit(0)
S = pd.DataFrame(rows); S["tau1_rel_err"] = S.tau1_fit / S.tau1_true - 1; S["tau2_rel_err"] = S.tau2_fit / S.tau2_true - 1; S["lag_err_s"] = S.lag_fit - S.lag_true
S.to_csv(os.path.join(folder, "benchmark_scores.csv"), index=False)
print(S[["name", "completion", "centre_err_median_px", "radius_bias_px", "tau1_true", "tau1_fit", "tau2_true", "tau2_fit", "lag_true", "lag_fit", "r2_ch1", "r2_ch2"]].round(2).to_string(index=False))

fig, ax = plt.subplots(2, 3, figsize=(13, 7.5))
a = S[S.series == "A"].sort_values("snr")
ax[0, 0].plot(a.snr, a.centre_err_median_px, "o-"); ax[0, 0].set(xscale="log", xlabel="SNR", ylabel="median centre error (px)", title="A: localization vs SNR")
ax[0, 1].plot(a.snr, a.tau1_rel_err * 100, "o-", label="ch1 (Rab5-like)"); ax[0, 1].plot(a.snr, a.tau2_rel_err * 100, "s-", label="ch2 (Rab7-like)"); ax[0, 1].axhline(0, color="k", lw=0.5)
ax[0, 1].set(xscale="log", xlabel="SNR", ylabel="tau error (%)", title="A: kinetics recovery vs SNR"); ax[0, 1].legend(fontsize=8)
ax[0, 2].plot(a.snr, a.lag_err_s, "o-"); ax[0, 2].axhline(0, color="k", lw=0.5); ax[0, 2].set(xscale="log", xlabel="SNR", ylabel="lag error (s)", title="A: Rab5->Rab7 lag error vs SNR")
b = S[S.series == "B"].sort_values("radius_px")
ax[1, 0].plot(b.radius_px, b.radius_bias_px, "o-"); ax[1, 0].axhline(0, color="k", lw=0.5); ax[1, 0].set(xlabel="true radius (px)", ylabel="radius bias (px)", title="B: size recovery")
c = S[S.series == "C"].sort_values("tau1_true")
ax[1, 1].plot(c.tau1_true, c.tau1_fit, "o", label="ch1"); ax[1, 1].plot(c.tau2_true, c.tau2_fit, "s", label="ch2"); lim = [0, max(c.tau2_true.max(), c.tau2_fit.max()) * 1.1]
ax[1, 1].plot(lim, lim, "k--", lw=0.7); ax[1, 1].set(xlabel="true tau (s)", ylabel="fitted tau (s)", title="C: tau recovery"); ax[1, 1].legend(fontsize=8)
o = S[S.series.isin(list("DEFGH"))]
ax[1, 2].barh(o.name, o.completion * 100); ax[1, 2].set(xlabel="frames tracked (%)", title="D-H: completion"); ax[1, 2].tick_params(axis="y", labelsize=7)
fig.tight_layout(); fig.savefig(os.path.join(folder, "benchmark_figure.png"), dpi=200)
print("wrote benchmark_scores.csv and benchmark_figure.png")
