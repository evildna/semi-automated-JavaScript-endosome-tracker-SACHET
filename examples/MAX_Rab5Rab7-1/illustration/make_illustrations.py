#!/usr/bin/env python3
"""Regenerate the illustration figures, movie and trace for MAX_Rab5Rab7-1.tif.

Channel 1 is Rab7 (shown red), channel 2 is Rab5 (shown green).

These are documentation figures made from the raw data in Python. They are NOT SACHET
output: the intensities come from a plain disc that follows the endosome, not from the
fitted contour, and no deconvolution is applied.

    python3 make_illustrations.py [path/to/MAX_Rab5Rab7-1.tif] [output_dir]

Needs numpy, scipy, matplotlib, tifffile and Pillow.
"""
import sys, os
from pathlib import Path
import numpy as np
import tifffile
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
tif = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "MAX_Rab5Rab7-1.tif"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
out.mkdir(parents=True, exist_ok=True)

PX, DT = 0.110, 10.0335          # um per pixel, seconds per frame (from the ImageJ metadata)
SEED = (51.0, 49.0)              # x, y on frame 1
A = tifffile.imread(tif).astype(float)          # T, C, Y, X
T, C, Y, X = A.shape

# --- follow the endosome: intensity-weighted centroid of the summed channels within 6 px,
#     then both channels in a disc of radius 8 px, background = median of a 10-14 px annulus
yy, xx = np.mgrid[0:Y, 0:X]
cx, cy = SEED
rec = []
for t in range(T):
    s = ndi.gaussian_filter(A[t, 0] + A[t, 1], 1.5)
    m = np.hypot(xx - cx, yy - cy) <= 6
    w = np.clip(s - np.percentile(s[m], 20), 0, None) * m
    if w.sum() > 0:
        cx, cy = (xx * w).sum() / w.sum(), (yy * w).sum() / w.sum()
    d = np.hypot(xx - cx, yy - cy)
    disc, ann = d <= 8, (d > 10) & (d <= 14)
    rec.append((t, t * DT, cx, cy,
                A[t, 0][disc].mean() - np.median(A[t, 0][ann]),
                A[t, 1][disc].mean() - np.median(A[t, 1][ann])))
R = np.array(rec)
cen = R[:, 2:4]
np.savetxt(out / "illustration_trace.csv",
           np.column_stack([R[:, 0] + 1, R[:, 1], R[:, 2], R[:, 3], R[:, 4], R[:, 5]]),
           delimiter=",", fmt="%.2f",
           header="frame,time_s,centre_x_px,centre_y_px,Rab7_ch1_disc_mean_bgcorr,Rab5_ch2_disc_mean_bgcorr",
           comments="")

LO = np.percentile(A[:, 0], 1), np.percentile(A[:, 0], 99.7)
HI = np.percentile(A[:, 1], 1), np.percentile(A[:, 1], 99.7)
def rgb(t):
    r = np.clip((A[t, 0] - LO[0]) / (LO[1] - LO[0]), 0, 1)
    g = np.clip((A[t, 1] - HI[0]) / (HI[1] - HI[0]), 0, 1)
    return np.dstack([r, g, np.zeros_like(r)])

plt.rcParams.update({"font.size": 11, "axes.labelsize": 11, "axes.titlesize": 11,
                     "legend.fontsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titleweight": "regular",
                     "savefig.dpi": 200, "savefig.bbox": "tight"})

# --- figure 1: seed placement
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), layout="constrained")
axes[0].imshow(rgb(0), interpolation="nearest")
axes[0].plot(*SEED, marker="+", ms=14, mew=2, color="w")
axes[0].add_patch(plt.Rectangle((SEED[0] - 14, SEED[1] - 14), 28, 28, ec="w", fc="none", lw=0.8, ls=":"))
axes[0].set_title("Seed at x = 51, y = 49, frame 1")
axes[0].plot([5, 5 + 1 / PX], [97, 97], color="w", lw=3)
axes[0].text(5, 94, "1 µm", color="w", fontsize=9)
h = 14
axes[1].imshow(rgb(0)[int(SEED[1]) - h:int(SEED[1]) + h, int(SEED[0]) - h:int(SEED[0]) + h],
               interpolation="nearest",
               extent=[SEED[0] - h, SEED[0] + h, SEED[1] + h, SEED[1] - h])
axes[1].plot(*SEED, marker="+", ms=18, mew=2, color="w")
axes[1].add_patch(Circle(SEED, 5.2, ec="w", fc="none", lw=0.8, ls="--"))
axes[1].set_title("Zoom: ring radius ≈ 0.6 µm")
for ax, letter in zip(axes, "ab"):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.text(-0.02, 1.08, letter, transform=ax.transAxes, fontweight="bold", fontsize=12)
fig.savefig(out / "fig1_seed.png"); plt.close(fig)

# --- figure 2: time montage
ts, h = [0, 12, 24, 36, 48, 60], 20
fig, axes = plt.subplots(3, len(ts), figsize=(7.2, 3.9), layout="constrained")
for j, t in enumerate(ts):
    cxc, cyc = int(round(cen[t, 0])), int(round(cen[t, 1]))
    sl = (slice(max(cyc - h, 0), cyc + h), slice(max(cxc - h, 0), cxc + h))
    z = np.zeros((2 * h, 2 * h))
    r = np.clip((A[t, 0] - LO[0]) / (LO[1] - LO[0]), 0, 1)[sl]
    g = np.clip((A[t, 1] - HI[0]) / (HI[1] - HI[0]), 0, 1)[sl]
    for i, im in enumerate([np.dstack([r, z, z]), np.dstack([z, g, z]), rgb(t)[sl]]):
        ax = axes[i, j]
        ax.imshow(im, interpolation="nearest")
        ax.add_patch(Circle((cen[t, 0] - (cxc - h), cen[t, 1] - (cyc - h)), 8,
                            ec="w", fc="none", lw=0.6, ls="--"))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
    axes[0, j].set_title(f"{t * DT / 60:.1f} min", fontsize=9)
for i, lab in enumerate(["Rab7 (ch 1)", "Rab5 (ch 2)", "merge"]):
    axes[i, 0].set_ylabel(lab, fontsize=9)
axes[2, 0].plot([2, 2 + 1 / PX], [2 * h - 3, 2 * h - 3], color="w", lw=2.5)
fig.savefig(out / "fig2_montage.png"); plt.close(fig)

# --- figure 3: channel intensities
t_min = R[:, 1] / 60
fig, ax = plt.subplots(figsize=(7.2, 3.4), layout="constrained")
for col, idx, lab in (("#C8102E", 4, "Rab7"), ("#00843D", 5, "Rab5")):
    ax.plot(t_min, R[:, idx], ".", ms=4, color=col, alpha=0.45)
    sm = ndi.uniform_filter1d(R[:, idx], 5)
    ax.plot(t_min, sm, "-", lw=2, color=col)
    ax.text(t_min[-1] + 0.15, sm[-1], lab, color=col, va="center", fontsize=11)
ax.set_xlabel("time (min)")
ax.set_ylabel("background-corrected mean (counts)")
ax.set_title("Rab5 falls and Rab7 rises on this endosome over ten minutes")
ax.margins(0.04); ax.set_xlim(-0.2, 11.6)
fig.savefig(out / "fig3_intensity.png"); plt.close(fig)

# --- movie
S, frames = 3, []
for t in range(T):
    img = Image.fromarray((rgb(t) * 255).astype(np.uint8)).resize((X * S, Y * S), Image.NEAREST)
    d = ImageDraw.Draw(img)
    cxp, cyp, rr = cen[t, 0] * S, cen[t, 1] * S, 8 * S
    d.ellipse([cxp - rr, cyp - rr, cxp + rr, cyp + rr], outline=(255, 255, 255), width=1)
    d.text((5, 4), f"{t * DT / 60:5.2f} min  frame {t + 1}/{T}", fill=(255, 255, 255))
    d.rectangle([5, Y * S - 12, 5 + int(round(S / PX)), Y * S - 9], fill=(255, 255, 255))
    d.text((5, Y * S - 26), "1 um", fill=(255, 255, 255))
    frames.append(img.convert("P", palette=Image.ADAPTIVE, colors=64))
frames[0].save(out / "movie_MAX_Rab5Rab7-1.gif", save_all=True, append_images=frames[1:],
               duration=140, loop=0, optimize=True)
print("written to", out)
