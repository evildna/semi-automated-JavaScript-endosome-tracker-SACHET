#!/usr/bin/env python3
"""Regenerate the illustration figures and movie for MAX_Rab5Rab7-1.tif.

Channel 1 is Rab7 (shown red), channel 2 is Rab5 (shown green).

Positions, radii and intensities are read from the reference SACHET run in
`../expected_output/Polygon Metric.csv`, so the figures show what SACHET itself measured
on this stack; only the pictures come from the raw data.

    python3 make_illustrations.py [path/to/MAX_Rab5Rab7-1.tif] [path/to/Polygon Metric.csv] [out_dir]

Needs numpy, pandas, matplotlib, tifffile and Pillow.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
tif = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "MAX_Rab5Rab7-1.tif"
csv = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "expected_output" / "Polygon Metric.csv"
out = Path(sys.argv[3]) if len(sys.argv) > 3 else HERE
out.mkdir(parents=True, exist_ok=True)

PX, DT = 0.110, 10.0335          # um per pixel, seconds per frame (from the ImageJ metadata)
SEED = (51.0, 49.0)              # x, y on frame 1
A = tifffile.imread(tif).astype(float)          # T, C, Y, X
T, C, Y, X = A.shape

P = pd.read_csv(csv)
cen = P[["X Centroid", "Y Centroid"]].values
rad = P["Median Radius"].values
rab7, rab5 = P["AVG Intensity-Red"].values, P["AVG Intensity-Green"].values
t_min = np.arange(len(P)) * DT / 60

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
axes[1].add_patch(Circle(cen[0], rad[0], ec="w", fc="none", lw=0.8, ls="--"))
axes[1].set_title(f"Zoom: the contour on frame 1, radius {rad[0] * PX * 1000:.0f} nm")
for ax, letter in zip(axes, "ab"):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.text(-0.02, 1.08, letter, transform=ax.transAxes, fontweight="bold", fontsize=12)
fig.savefig(out / "fig1_seed.png"); plt.close(fig)

# --- figure 2: time montage, at the contour's own position and radius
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
        ax.add_patch(Circle((cen[t, 0] - (cxc - h), cen[t, 1] - (cyc - h)), rad[t],
                            ec="w", fc="none", lw=0.6, ls="--"))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
    axes[0, j].set_title(f"{t * DT / 60:.1f} min", fontsize=9)
for i, lab in enumerate(["Rab7 (ch 1)", "Rab5 (ch 2)", "merge"]):
    axes[i, 0].set_ylabel(lab, fontsize=9)
axes[2, 0].plot([2, 2 + 1 / PX], [2 * h - 3, 2 * h - 3], color="w", lw=2.5)
fig.savefig(out / "fig2_montage.png"); plt.close(fig)

# --- figure 3: the ring intensities SACHET reported
fig, ax = plt.subplots(figsize=(7.2, 3.4), layout="constrained")
for col, y, lab in (("#C8102E", rab7, "Rab7"), ("#00843D", rab5, "Rab5")):
    ax.plot(t_min, y, ".", ms=4, color=col, alpha=0.45)
    sm = np.convolve(y, np.ones(5) / 5, mode="same"); sm[:2], sm[-2:] = y[:2], y[-2:]
    ax.plot(t_min, sm, "-", lw=2, color=col)
    ax.text(t_min[-1] + 0.15, sm[-1], lab, color=col, va="center", fontsize=11)
ax.set_xlabel("time (min)")
ax.set_ylabel("mean ring intensity (counts)")
ax.set_title("The reference run: Rab5 falls, Rab7 rises")
ax.margins(0.04); ax.set_xlim(-0.2, 11.0)
fig.savefig(out / "fig3_intensity.png"); plt.close(fig)

# --- figure 4: contour size and the path it travelled
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
axes[0].plot(t_min, rad * PX * 1000, "-", lw=1.5, color="#333333")
axes[0].set_xlabel("time (min)"); axes[0].set_ylabel("median radius (nm)")
axes[0].set_title("Contour radius stays near 600 nm")
axes[1].plot(cen[:, 0], cen[:, 1], "-", lw=1.2, color="#333333")
axes[1].plot(*cen[0], "o", ms=6, color="#00843D")
axes[1].plot(*cen[-1], "s", ms=6, color="#C8102E")
axes[1].text(cen[0, 0] + 0.6, cen[0, 1], "start", fontsize=9, color="#00843D")
axes[1].text(cen[-1, 0] + 0.6, cen[-1, 1], "end", fontsize=9, color="#C8102E")
axes[1].set_xlabel("x (px)"); axes[1].set_ylabel("y (px)"); axes[1].invert_yaxis()
travel = np.hypot(*(cen[-1] - cen[0]))
axes[1].set_title(f"The endosome travels {travel * PX:.2f} µm")
for ax, letter in zip(axes, "ab"):
    ax.margins(0.08)
    ax.text(-0.14, 1.06, letter, transform=ax.transAxes, fontweight="bold", fontsize=12)
fig.savefig(out / "fig4_contour.png"); plt.close(fig)

# --- movie, with the contour position and radius of the reference run
S, frames = 3, []
for t in range(T):
    img = Image.fromarray((rgb(t) * 255).astype(np.uint8)).resize((X * S, Y * S), Image.NEAREST)
    d = ImageDraw.Draw(img)
    cxp, cyp, rr = cen[t, 0] * S, cen[t, 1] * S, rad[t] * S
    d.ellipse([cxp - rr, cyp - rr, cxp + rr, cyp + rr], outline=(255, 255, 255), width=1)
    d.text((5, 4), f"{t * DT / 60:5.2f} min  frame {t + 1}/{T}", fill=(255, 255, 255))
    d.rectangle([5, Y * S - 12, 5 + int(round(S / PX)), Y * S - 9], fill=(255, 255, 255))
    d.text((5, Y * S - 26), "1 um", fill=(255, 255, 255))
    frames.append(img.convert("P", palette=Image.ADAPTIVE, colors=64))
frames[0].save(out / "movie_MAX_Rab5Rab7-1.gif", save_all=True, append_images=frames[1:],
               duration=140, loop=0, optimize=True)
print("written to", out)
