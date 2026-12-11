# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""(1) Lagrangian vs Eulerian 24 h (12-12 UTC) ORCA025 displacement, July 2019, and its effect on vorticity at L.
(2) Vorticity signal (OSI455, ORCA025) vs noise floors per L; preview correlation.
(3) beta_evp > nn_nevp share."""
import glob, json, numpy as np, xarray as xr, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay
from proto import *
from spectra import osi_day
from spectra2 import grid_L
from test_ops import grad_on_grid

root = K.DATA_ROOTS["v2"]; g = K.load_grid("ORCA025", root); dom = g["dom"]; ax = model_axes(dom); ic = K.interior_cols(g)
T0, T1 = np.datetime64("2019-06-30T12:00"), np.datetime64("2019-07-31T12:00")
U, V, A, BE = [], [], [], []
for f in sorted(glob.glob(f"{root}/ORCA025/*_3h_icemod_*.nc")):
    with xr.open_dataset(f) as ds:
        b = ds.time_counter_bounds.values; s = np.nonzero((b[:, 0] >= T0) & (b[:, 1] <= T1))[0]
        if s.size:
            U.append(np.nan_to_num(ds.sivelu[s].values).astype("f4")); V.append(np.nan_to_num(ds.sivelv[s].values).astype("f4"))
            A.append(np.nan_to_num(ds.siconc[s].values).astype("f4")); BE.append(ds.beta_evp[s].values.astype("f4"))
U, V, A, BE = map(np.concatenate, (U, V, A, BE)); assert U.shape[0] == 248

# (3) convergence
ice = (A > K.ICE_MIN) & g["tmask"][None]
w = g["e1e2t"][None] * ice
unconv = np.nansum(w * (BE > 500)) / np.sum(w)
print(f"(3) July ORCA025: ice-area share with beta_evp > 500: {100*unconv:.1f}%")

# (1) Lagrangian vs Eulerian (12.5 km EASE2 conservative remap, bilinear RegularGridInterpolator, every 3rd day)
from scipy.interpolate import RegularGridInterpolator as RGI
bgs = {L: grid_L(L * 1e3) for L in (75, 150, 225, 300)}
fine = grid_L(12.5e3); sub = model_subcells(g, 2)
xa, ya = fine["x"], fine["y"][::-1]
sel = (fine["lat"] < -52) & (fine["lat"] > -80); sx, sy = fine["X"][sel], fine["Y"][sel]
stats = {L: {"dv_rms": [], "v_rms": [], "dz_rms": [], "z_rms": []} for L in bgs}
for day in range(0, 31, 3):
    fx, fy = [], []
    for r in range(8 * day, 8 * day + 8):
        ux, uy = model_to_polar(U[r].astype("f8"), V[r].astype("f8"), dom, ax)
        icem = ((A[r] > K.ICE_MIN) & g["tmask"])[:, ic]
        m, _ = remap_model(np.stack([np.where(icem, ux[:, ic], np.nan), np.where(icem, uy[:, ic], np.nan)]), g, fine, 2, 0.5, sub)
        fx.append(RGI((ya, xa), m[0][::-1], bounds_error=False)); fy.append(RGI((ya, xa), m[1][::-1], bounds_error=False))
    ue = np.zeros_like(sx); ve = np.zeros_like(sx); x, y = sx.copy(), sy.copy(); dt = 2700.0
    for r in range(8):
        p0 = np.c_[sy, sx]; ue += fx[r](p0) / 8; ve += fy[r](p0) / 8
        for _ in range(4):
            p = np.c_[y, x]; u1, v1 = fx[r](p), fy[r](p)
            p2 = np.c_[y + dt * v1, x + dt * u1]; u2, v2 = fx[r](p2), fy[r](p2)
            x = x + 0.5 * dt * (u1 + u2); y = y + 0.5 * dt * (v1 + v2)
    ul, vl = (x - sx) / 86400, (y - sy) / 86400
    ok = np.isfinite(ue) & np.isfinite(ul)
    for L, bg in bgs.items():
        ME, _ = box_average(sx[ok], sy[ok], np.ones(ok.sum()), np.stack([ue[ok], ve[ok]]), bg, 0.0)
        ML, _ = box_average(sx[ok], sy[ok], np.ones(ok.sum()), np.stack([ul[ok], vl[ok]]), bg, 0.0)
        _, cov = box_average(sx[ok], sy[ok], np.ones(ok.sum()) * (12.5e3) ** 2, np.ones((1, ok.sum())), bg, 0.0)
        good = cov[0] >= 0.9
        ME = np.where(good, ME, np.nan); ML = np.where(good, ML, np.nan)
        zE = grad_on_grid(ME, bg)[0]["zeta"]; zL = grad_on_grid(ML, bg)[0]["zeta"]
        st = stats[L]; dv = np.hypot(ME[0] - ML[0], ME[1] - ML[1]); v = np.hypot(*ME)
        st["dv_rms"].append(np.nanmean(dv**2)); st["v_rms"].append(np.nanmean(v**2))
        st["dz_rms"].append(np.nanmean((zE - zL) ** 2)); st["z_rms"].append(np.nanmean(zE**2))
    print("day", day, flush=True)
print("(1) Lagrangian - Eulerian, ORCA025 July daily, box-averaged at L")
for L, st in stats.items():
    print(f"  L={L:3d} km  |dv| rms {np.sqrt(np.mean(st['dv_rms']))*86.4:.2f} km/day (speed rms {np.sqrt(np.mean(st['v_rms']))*86.4:.1f})"
          f"   dzeta rms {np.sqrt(np.mean(st['dz_rms'])):.2e}  zeta rms {np.sqrt(np.mean(st['z_rms'])):.2e}")

# (2) vorticity signal vs noise, OSI455 and ORCA025 (Eulerian, 12-12) at L, July
from spectra2 import remapped_daily
noise = json.load(open("test_ops_results.json"))["T3"]
out = {}
for L in (75, 150, 225, 300):
    bg = grid_L(L * 1e3); k = L // 75
    M = remapped_daily("ORCA025", bg)
    zo, zm = [], []
    for t, day in enumerate(pd.date_range("2019-07-01", "2019-07-31")):
        ux, uy, sig, _, _ = osi_day(day)
        blk = lambda a: a.reshape(144 // k, k, 144 // k, k)
        cnt = np.isfinite(blk(ux)).sum((1, 3))
        O = np.stack([np.nanmean(blk(ux), (1, 3)), np.nanmean(blk(uy), (1, 3))])
        O = np.where(cnt >= 0.75 * k * k, O, np.nan)
        a = grad_on_grid(O, bg)[0]["zeta"]; b = grad_on_grid(M[t], bg)[0]["zeta"]
        ok = np.isfinite(a) & np.isfinite(b); zo.append(a[ok]); zm.append(b[ok])
    zo, zm = np.concatenate(zo), np.concatenate(zm)
    nz = noise[f"L{L}"]
    row = dict(n=int(zo.size), osi_rms=float(zo.std()), model_rms=float(zm.std()), r=float(np.corrcoef(zo, zm)[0, 1]),
               noise_white=nz["O_white_zeta"], noise_corr150=nz["O_corr150_zeta"],
               frac_sig_white=float(np.mean(abs(zo) > 2 * nz["O_white_zeta"])),
               frac_sig_corr150=float(np.mean(abs(zo) > 2 * nz["O_corr150_zeta"])))
    out[L] = row
    print(f"(2) L={L:3d}  n={row['n']}  zeta rms OSI {row['osi_rms']:.2e}  ORCA025 {row['model_rms']:.2e}  r={row['r']:.2f}  "
          f"noise(white,2.6km) {row['noise_white']:.1e} sig {100*row['frac_sig_white']:.0f}%  noise(corr150) {row['noise_corr150']:.1e} sig {100*row['frac_sig_corr150']:.0f}%")
json.dump(dict(stats={L: {k: float(np.sqrt(np.mean(v))) for k, v in s.items()} for L, s in stats.items()}, sig=out, unconv=float(unconv)),
          open("final_stats.json", "w"))
