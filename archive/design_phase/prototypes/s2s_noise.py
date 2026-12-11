# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""S2S: pair-specific matching error from triplet closure, d_AC - (d_AB + d_BC at the A->B end point), nominal
vectors only (flag 0). Swath geolocation errors cancel in the closure, so this is a lower bound on the error."""
import glob, re, json, numpy as np, xarray as xr, pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.signal import detrend
B = "/home/waynedj/Data/seaicedrift/osisaf/S2S/2019/07"
files = sorted(glob.glob(f"{B}/*/*.nc")); rx = re.compile(r"_(\d{14})w_(\d{14})w\.nc")
idx = {}
for f in files:
    a, b = rx.search(f).groups(); idx[(pd.Timestamp(a), pd.Timestamp(b))] = f
starts = sorted({k[0] for k in idx});
def load(f):
    d = xr.open_dataset(f, decode_times=False)
    ok = d.flag.values[0] == 0
    return np.where(ok, d.driftX.values[0], np.nan), np.where(ok, d.driftY.values[0], np.nan), d.xc.values, d.yc.values
rng = np.random.default_rng(0)
keys = list(idx); rng.shuffle(keys)
res = {"h": [], "rx": [], "ry": [], "dAC": []}; ntrip = 0
for (A, C) in keys:
    h = (C - A) / pd.Timedelta("1h")
    if not (18 <= h <= 30): continue
    mids = [s for s in starts if A < s < C and 0.35 <= (s - A) / (C - A) <= 0.65]
    found = False
    for Bm in mids:
        if (A, Bm) in idx and (Bm, C) in idx: found = True; break
    if not found: continue
    xAC, yAC, xc, yc = load(idx[(A, C)]); xAB, yAB, _, _ = load(idx[(A, Bm)]); xBC, yBC, _, _ = load(idx[(Bm, C)])
    X, Y = np.meshgrid(xc, yc)
    ok = np.isfinite(xAC) & np.isfinite(xAB)
    if ok.sum() < 20: continue
    # d_BC at the A->B end position (bilinear on the 62.5 km grid; yc descending -> flip)
    ix = RegularGridInterpolator((yc[::-1], xc), xBC[::-1], bounds_error=False)
    iy = RegularGridInterpolator((yc[::-1], xc), yBC[::-1], bounds_error=False)
    pts = np.c_[(Y + yAB)[ok], (X + xAB)[ok]]
    bx, by = ix(pts), iy(pts); good = np.isfinite(bx) & np.isfinite(by)
    rxv = (xAC[ok] - xAB[ok] - bx)[good]; ryv = (yAC[ok] - yAB[ok] - by)[good]
    res["rx"] += rxv.tolist(); res["ry"] += ryv.tolist(); res["dAC"] += np.hypot(xAC[ok], yAC[ok])[good].tolist()
    res["h"].append(h); ntrip += 1
    if ntrip >= 150: break
r = np.r_[res["rx"], res["ry"]]
mad = 1.4826 * np.median(np.abs(r - np.median(r)))
print("triplets", ntrip, "residual components", r.size)
print("closure rms km %.2f  robust sigma %.2f  -> per-vector sigma (rms/sqrt3) %.2f  robust %.2f" % (r.std(), mad, r.std() / np.sqrt(3), mad / np.sqrt(3)))
print("residual pct", np.percentile(r, [1, 5, 50, 95, 99]))
print("median |d_AC| km", np.median(res["dAC"]))
json.dump(dict(ntrip=ntrip, rms=float(r.std()), robust=float(mad), sigma=float(mad / np.sqrt(3)), sigma_rms=float(r.std() / np.sqrt(3))), open("s2s_noise.json", "w"))
