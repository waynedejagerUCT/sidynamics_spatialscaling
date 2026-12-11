# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""S2S vs ORCA025 coherence. Pairs grouped by interval; model = overlap-weighted mean of 3 h records over the
swath window, remapped (conservative) to the S2S 62.5 km polar-stereographic boxes. Obs vectors rebuilt
physically from start/end positions. Nominal flag 0 only."""
import glob, re, json, numpy as np, xarray as xr, pandas as pd
from pyproj import CRS, Transformer
from proto import *
from spectra import runs, LBINS, LC
from spectra2 import psd_pair, Acc

B = "/home/waynedj/Data/seaicedrift/osisaf/S2S/2019/07"
files = sorted(glob.glob(f"{B}/*/*.nc")); rx = re.compile(r"_(\d{14})w_(\d{14})w\.nc")
pairs = [(pd.Timestamp(rx.search(f).group(1)), pd.Timestamp(rx.search(f).group(2)), f) for f in files]
d0 = xr.open_dataset(files[0], decode_times=False)
ps = CRS.from_proj4(d0.Polar_Stereographic_Grid.proj4_string)
fw = Transformer.from_crs("EPSG:4326", ps, always_xy=True); iv = Transformer.from_crs(ps, "EPSG:4326", always_xy=True)
xc, yc = d0.xc.values * 1e3, d0.yc.values * 1e3; L = 62.5e3
Xc, Yc = np.meshgrid(xc, yc); lon0, lat0 = iv.transform(Xc, Yc)
bg = dict(x=xc, y=yc, L=L)

# model: ORCA025 3 h records 12 Jul - 1 Aug
root = K.DATA_ROOTS["v2"]; g = K.load_grid("ORCA025", root); dom = g["dom"]; ax = model_axes(dom); ic = K.interior_cols(g)
U, V, A, TB = [], [], [], []
for f in sorted(glob.glob(f"{root}/ORCA025/*_3h_icemod_*.nc")):
    with xr.open_dataset(f) as ds:
        b = ds.time_counter_bounds.values
        s = np.nonzero((b[:, 1] > np.datetime64("2019-07-12")) & (b[:, 0] < np.datetime64("2019-08-01")))[0]
        if s.size:
            U.append(np.nan_to_num(ds.sivelu[s].values).astype("f4")); V.append(np.nan_to_num(ds.sivelv[s].values).astype("f4"))
            A.append(np.nan_to_num(ds.siconc[s].values).astype("f4")); TB.append(b[s])
U, V, A, TB = map(np.concatenate, (U, V, A, TB))
# sub-cells in the S2S projection
dsub = 2; dom_lon_f, dom_lat_f = dom.glamf.values, dom.gphif.values
xf, yf = fw.transform(dom_lon_f, dom_lat_f)
xf = np.vstack([2 * xf[:1] - xf[1:2], xf]); yf = np.vstack([2 * yf[:1] - yf[1:2], yf])
c = [(np.roll(xf, 1, 1)[:-1], np.roll(yf, 1, 1)[:-1]), (xf[:-1], yf[:-1]), (xf[1:], yf[1:]), (np.roll(xf, 1, 1)[1:], np.roll(yf, 1, 1)[1:])]
s_ = (np.arange(dsub) + 0.5) / dsub; S, T_ = [a.ravel() for a in np.meshgrid(s_, s_)]
bil = lambda k: ((1-S)*(1-T_)*c[0][k][..., None] + S*(1-T_)*c[1][k][..., None] + S*T_*c[2][k][..., None] + (1-S)*T_*c[3][k][..., None])
xs, ys = bil(0)[:, ic], bil(1)[:, ic]; w = np.repeat((g["e1e2t"][:, ic] / dsub**2)[..., None], dsub * dsub, -1)
def remap(vals):
    n = xs.shape[-1]; vv = np.repeat(vals[..., None], n, -1).reshape(vals.shape[0], -1)
    m, cn = box_average(xs.ravel(), ys.ravel(), w.ravel(), vv, bg, 0.0)
    _, ca = box_average(xs.ravel(), ys.ravel(), w.ravel(), np.ones((1, vv.shape[1])), bg, 0.0)
    cov = cn[0] / np.where(ca[0] > 0, ca[0], 1)
    return np.where((cov >= 0.9) & (ca[0] > 0.5), m, np.nan)

def model_window(t0, t1):
    a, b = TB[:, 0], TB[:, 1]
    ov = (np.minimum(b, t1) - np.maximum(a, t0)) / np.timedelta64(1, "s"); ov = np.clip(ov, 0, None)
    wts = ov / ov.sum(); sel = wts > 0
    u = np.tensordot(wts[sel], U[sel], 1); v = np.tensordot(wts[sel], V[sel], 1); aa = np.tensordot(wts[sel], A[sel], 1)
    ux, uy = model_to_polar(u, v, dom, ax); ice = ((aa > K.ICE_MIN) & g["tmask"])[:, ic]
    return remap(np.stack([np.where(ice, ux[:, ic], np.nan), np.where(ice, uy[:, ic], np.nan)]))

def obs(f):
    d = xr.open_dataset(f, decode_times=False); ok = d.flag.values[0] == 0
    dx, dy = d.driftX.values[0] * 1e3, d.driftY.values[0] * 1e3
    lon1, lat1 = iv.transform(Xc + dx, Yc + dy)
    P0, P1 = xyz(lon0, lat0), xyz(np.asarray(lon1), np.asarray(lat1)); bx, by = polar_basis(lon0, lat0)
    return np.where(ok, R * np.sum((P1 - P0) * bx, -1), np.nan), np.where(ok, R * np.sum((P1 - P0) * by, -1), np.nan)

if __name__ == "__main__":
    rng = np.random.default_rng(3); res = {"lambda_km": (LC / 1e3).tolist()}
    for lab, (hmin, hmax) in {"h3-9": (3, 9), "h20-28": (20, 28), "h44-52": (44, 52), "h60-72": (60, 72)}.items():
        cand = [p for p in pairs if hmin <= (p[1] - p[0]) / pd.Timedelta("1h") <= hmax and p[0] >= pd.Timestamp("2019-07-13")]
        pick = [cand[i] for i in rng.choice(len(cand), min(120, len(cand)), replace=False)]
        acc = Acc(["Po", "Pm", "C"]); nvec = 0
        for (t0, t1, f) in pick:
            T = (t1 - t0).total_seconds(); ox, oy = obs(f); ox, oy = ox / T, oy / T
            M = model_window(np.datetime64(t0), np.datetime64(t1)); O = np.stack([ox, oy])
            valid = np.isfinite(ox) & np.isfinite(M[0]); nvec += valid.sum()
            for axis in (0, 1):
                Oa = O if axis == 1 else O.transpose(0, 2, 1); Ma = M if axis == 1 else M.transpose(0, 2, 1); VL = valid if axis == 1 else valid.T
                for j in range(VL.shape[0]):
                    for s in runs(VL[j], 12):
                        po, pm, cc, k = psd_pair(Oa[:, j, s:s+12], Ma[:, j, s:s+12], L); acc.add(k, Po=po, Pm=pm, C=cc)
        res[lab] = acc.get() | {"npairs": len(pick), "nvec": int(nvec)}
        out = res[lab]; print(lab, "pairs", len(pick), "matched vectors", nvec, "segments", int(max(out["n"])))
        for i, l in enumerate(LC / 1e3):
            if out["n"][i]: print(f"   {l:5.0f} km  obs/model {out['Po'][i]/out['Pm'][i]:5.2f}  coh {out['C'][i]/np.sqrt(out['Po'][i]*out['Pm'][i]):5.2f}")
    json.dump(res, open("s2s_coh.json", "w"))
