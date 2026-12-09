"""Synthetic two-channel hollow-endosome time-lapses with known ground truth, for benchmarking SACHET.

Image model (per frame, per channel):
  membrane shell : Gaussian radial profile exp(-(r-R)^2 / 2w^2) around a sub-pixel centre, w = membrane half-thickness
  lumen          : LUMEN_FRAC x membrane amplitude inside the shell (hollow endosome)
  PSF            : Gaussian, sigma = PSF_SIGMA px (matches SACHET default 1.5)
  background     : uniform cytosol + smooth gradient + wandering distractor puncta (both channels)
  kinetics       : ch1 (Rab5-like)  A1*(0.5 - atan((t-t0)/tau1)/pi) + floor
                   ch2 (Rab7-like)  A2*(0.5 + atan((t-t0-lag)/tau2)/pi) + floor
  noise          : Poisson (photon counts) + Gaussian read noise; SNR := (membrane peak - background)/sigma_noise(background)
Output: ImageJ hyperstack TIFF (TCYX, uint16), per-frame ground-truth CSV, manifest, Fiji seed macro.
"""
import numpy as np, json, os, csv
import tifffile
from scipy.ndimage import gaussian_filter

OUT = "sachet_benchmark"
os.makedirs(OUT, exist_ok=True)
PX = 0.108            # um / px (60x, sCMOS 6.5 um / 60) -- adjust in manifest if your system differs
PSF_SIGMA = 1.5       # px
MEMBRANE_W = 0.8      # px, half-thickness of the shell before PSF
LUMEN_FRAC = 0.10
READ_NOISE = 2.0      # counts
OVERSAMPLE = 4
RNG_BASE = 20260920

def arctan_curve(t, t0, tau, rising):
    s = np.arctan((t - t0) / tau) / np.pi
    return 0.5 + s if rising else 0.5 - s

def render_frame(shape, cx, cy, R, ax_ratio, theta, amp, bg, lumen_frac):
    """Noise-free single-channel frame (float counts) with a hollow ring of radius R (px; geometric mean for ellipse)."""
    H, W_ = shape
    o = OVERSAMPLE
    yy, xx = np.mgrid[0:H*o, 0:W_*o] / o + 0.5/o - 0.5     # pixel-centre coordinates in original px units
    dx, dy = xx - cx, yy - cy
    c, s = np.cos(theta), np.sin(theta)
    u = (c*dx + s*dy) / np.sqrt(ax_ratio)        # ellipse with axes R*sqrt(ar), R/sqrt(ar)
    v = (-s*dx + c*dy) * np.sqrt(ax_ratio)
    r = np.hypot(u, v)
    shell = np.exp(-(r - R)**2 / (2*MEMBRANE_W**2))
    lumen = (r < R - MEMBRANE_W) * lumen_frac
    img = amp * np.maximum(shell, lumen)
    img = img.reshape(H, o, W_, o).mean(axis=(1, 3))
    img = gaussian_filter(img, PSF_SIGMA)
    return img + bg

def ring_mean(img, cx, cy, R, band=2.0):
    H, W_ = img.shape
    yy, xx = np.mgrid[0:H, 0:W_]
    r = np.hypot(xx - cx, yy - cy)
    m = (r >= R - band) & (r <= R + band)
    return float(img[m].mean())

def make_stack(name, *, T=100, dt=10.0, size=96, R=6.0, snr=8.0, step=0.3, drift=(0, 0),
               tau1=60.0, tau2=90.0, t0=450.0, lag=120.0, A1=1.0, A2=1.0, floor1=0.10, floor2=0.10,
               bg=100.0, bleach_tau=None, ax_ratio=1.0, ax_ratio_amp=0.0, pulsate=0.0,
               n_distract=6, distract_amp=0.6, seed=0, note=""):
    rng = np.random.default_rng(RNG_BASE + seed)
    t = np.arange(T) * dt
    # membrane peak amplitude in counts: choose so that SNR at full amplitude holds for the *brighter* channel at t=0/end
    sigma_bg = np.sqrt(bg + READ_NOISE**2)
    peak = snr * sigma_bg
    # ring peak after PSF is lower than the shell amplitude; calibrate with a probe render
    probe = render_frame((size, size), size/2, size/2, R, 1.0, 0.0, 1.0, 0.0, LUMEN_FRAC)
    gain = 1.0 / probe.max()                       # so that rendered ring peak == amp
    k1 = arctan_curve(t, t0, tau1, rising=False)   # 1 -> 0
    k2 = arctan_curve(t, t0 + lag, tau2, rising=True)
    amp1 = peak * (floor1 + (1 - floor1) * k1) * A1
    amp2 = peak * (floor2 + (1 - floor2) * k2) * A2
    if bleach_tau:
        amp1 = amp1 * np.exp(-t / bleach_tau); amp2 = amp2 * np.exp(-t / bleach_tau)
    # trajectory: random walk + drift, reflected inside a margin
    pos = np.zeros((T, 2)); pos[0] = [size/2 + rng.uniform(-3, 3), size/2 + rng.uniform(-3, 3)]
    for i in range(1, T):
        pos[i] = pos[i-1] + rng.normal(0, step, 2) + np.array(drift)
    margin = R + 8
    pos = np.clip(pos, margin, size - 1 - margin)
    # shape over time
    ar = ax_ratio + ax_ratio_amp * np.sin(2*np.pi*t / (T*dt/2.5))
    theta = 2*np.pi*t / (T*dt)
    Rt = R * (1 + pulsate * np.sin(2*np.pi*t / (T*dt/3)))
    # distractor puncta
    d_pos = rng.uniform(4, size-4, (n_distract, 2)); d_amp = rng.uniform(0.3, 1.0, n_distract) * distract_amp * peak
    d_ch = rng.integers(0, 2, n_distract)
    grad = np.linspace(-0.15, 0.15, size)[None, :] * bg
    stack = np.zeros((T, 2, size, size), np.uint16); truth = []
    for i in range(T):
        cx, cy = pos[i]
        f1 = render_frame((size, size), cx, cy, Rt[i], ar[i], theta[i], gain*amp1[i], bg, LUMEN_FRAC) + grad
        f2 = render_frame((size, size), cx, cy, Rt[i], ar[i], theta[i], gain*amp2[i], bg, LUMEN_FRAC) + grad.T
        d_pos += rng.normal(0, 0.8, d_pos.shape); d_pos = np.clip(d_pos, 3, size-4)
        yy, xx = np.mgrid[0:size, 0:size]
        for (dx_, dy_), a_, ch in zip(d_pos, d_amp, d_ch):
            blob = a_ * np.exp(-((xx-dx_)**2 + (yy-dy_)**2) / (2*PSF_SIGMA**2))
            if ch == 0: f1 += blob
            else: f2 += blob
        m1, m2 = ring_mean(f1 - bg, cx, cy, Rt[i]), ring_mean(f2 - bg, cx, cy, Rt[i])
        n1 = rng.poisson(np.clip(f1, 0, None)) + rng.normal(0, READ_NOISE, f1.shape)
        n2 = rng.poisson(np.clip(f2, 0, None)) + rng.normal(0, READ_NOISE, f2.shape)
        stack[i, 0] = np.clip(n1, 0, 65535).astype(np.uint16); stack[i, 1] = np.clip(n2, 0, 65535).astype(np.uint16)
        truth.append(dict(frame=i+1, time_s=t[i], cx_px=cx, cy_px=cy, radius_px=Rt[i], axis_ratio=ar[i], theta_rad=theta[i],
                          ch1_model=amp1[i]/peak, ch2_model=amp2[i]/peak, ch1_ring_mean_noisefree=m1, ch2_ring_mean_noisefree=m2))
    path = os.path.join(OUT, name + ".tif")
    tifffile.imwrite(path, stack, imagej=True, resolution=(1/PX, 1/PX),
                     metadata={"axes": "TCYX", "unit": "um", "finterval": dt, "spacing": 1.0,
                               "Labels": [f"{'Rab5-like' if c==0 else 'Rab7-like'} t={i+1}" for i in range(T) for c in range(2)]})
    with open(os.path.join(OUT, name + "_truth.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(truth[0].keys())); w.writeheader(); w.writerows(truth)
    return dict(name=name, file=name + ".tif", truth=name + "_truth.csv", T=T, dt_s=dt, size_px=size, pixel_um=PX,
                radius_px=R, radius_um=round(R*PX, 3), snr=snr, step_px=step, drift_px=list(drift), tau1_s=tau1, tau2_s=tau2,
                t0_ch1_s=t0, t0_ch2_s=t0 + lag, lag_s=lag, floor1=floor1, floor2=floor2, bleach_tau_s=bleach_tau,
                axis_ratio=ax_ratio, axis_ratio_amp=ax_ratio_amp, pulsate=pulsate, n_distractors=n_distract,
                seed_x=round(pos[0, 0], 2), seed_y=round(pos[0, 1], 2), psf_sigma_px=PSF_SIGMA,
                suggested_LINE_LENGTH_px=int(np.ceil(R*(1 + pulsate)*1.4 + 4)), note=note)

manifest = []
# A. SNR sweep (radius 6 px = 0.65 um diameter 1.3 um)
for k, snr in enumerate([2, 3, 5, 8, 15, 30]):
    manifest.append(make_stack(f"A_snr{snr:02d}", snr=snr, seed=100+k, note="SNR sweep; R=6 px"))
# B. size sweep at SNR 8
for k, R in enumerate([3, 5, 8, 12, 20]):
    manifest.append(make_stack(f"B_radius{R:02d}px", R=R, size=96 if R <= 12 else 128, snr=8, seed=200+k, note="size sweep; SNR 8"))
# C. tau sweep (both channels scaled together, lag fixed 120 s)
for k, tau in enumerate([20, 60, 120, 240]):
    manifest.append(make_stack(f"C_tau{tau:03d}s", tau1=tau, tau2=1.5*tau, snr=8, seed=300+k, note="kinetics sweep; SNR 8, R=6"))
# D. motion sweep
for k, (st, dr) in enumerate([(1.0, (0, 0)), (2.5, (0, 0)), (1.0, (0.4, 0.2))]):
    manifest.append(make_stack(f"D_motion_step{st:.1f}_drift{dr[0]:.1f}", step=st, drift=dr, snr=8, seed=400+k, note="motion sweep; SNR 8, R=6"))
# E. shape: ellipse with rotating, breathing axis ratio; pulsating radius
manifest.append(make_stack("E_ellipse", ax_ratio=1.3, ax_ratio_amp=0.2, snr=8, seed=500, note="deforming ellipse, axis ratio 1.1-1.5, rotating"))
manifest.append(make_stack("E_pulsate", pulsate=0.25, snr=8, seed=501, note="radius oscillates +/-25%"))
# F. photobleaching, dense distractors, unequal channel brightness
manifest.append(make_stack("F_bleach", bleach_tau=900.0, snr=8, seed=600, note="exponential bleaching, tau_bleach 900 s"))
manifest.append(make_stack("F_dense_distractors", n_distract=25, distract_amp=1.0, snr=8, seed=601, note="25 bright wandering puncta"))
manifest.append(make_stack("F_dim_ch2", A2=0.3, snr=8, seed=602, note="Rab7-like channel at 30% brightness"))
# G. high-temporal-resolution Fig.1-like event: 1 s interval, tau 24/42 s, lag 13 s
manifest.append(make_stack("G_hires_1s", T=300, dt=1.0, tau1=24, tau2=42, t0=130, lag=13, snr=8, step=0.15, seed=700, note="Fig.1-like: 1 s interval, tau 24/42 s, lag 13 s"))
# H. replicates for inter-operator agreement (same params, different noise/trajectory)
for k in range(3):
    manifest.append(make_stack(f"H_replicate{k+1}", snr=5, seed=800+k, note="replicate set at SNR 5 for inter-operator / repeat-seeding agreement"))

with open(os.path.join(OUT, "manifest.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(manifest[0].keys())); w.writeheader(); w.writerows(manifest)
json.dump(manifest, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)

# Fiji macro: opens each stack, places the seed point ROI in frame 1 (channel 2 shown), ready for the SACHET script
lines = ['// Opens each benchmark stack and places the seed point ROI on frame 1. Then run SACHET_Endosome_Tracking.js.',
         '// Set dir to the folder containing the .tif files. Save the "Polygon Metric" table as <name>_sachet.csv in the same folder.',
         'dir = getDirectory("Choose the sachet_benchmark folder");', 'names = newArray(' + ", ".join(f'"{m["name"]}"' for m in manifest) + ');',
         'sx = newArray(' + ", ".join(str(m["seed_x"]) for m in manifest) + ');', 'sy = newArray(' + ", ".join(str(m["seed_y"]) for m in manifest) + ');',
         'i = getNumber("Stack index (0-" + (names.length-1) + ")", 0);',
         'open(dir + names[i] + ".tif"); Stack.setFrame(1); Stack.setChannel(2); makePoint(sx[i], sy[i]);',
         'print("Seed for " + names[i] + ": (" + sx[i] + ", " + sy[i] + ")  -- now run SACHET_Endosome_Tracking.js");']
open(os.path.join(OUT, "open_and_seed.ijm"), "w").write("\n".join(lines))
print(len(manifest), "stacks written to", OUT)
