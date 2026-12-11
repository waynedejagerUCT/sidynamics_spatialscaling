# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""1D along-row spectra of velocity (KE) and vorticity, July 2019, daily (12-12 UTC) means.
Model: native i-rows 58-68S in ice. OSI455: EASE2 rows/columns, flags {20,30}; noise spectrum by Monte Carlo
from uncert_dX_and_dY. ORCA025 point-sampled at OSI nodes for a matched comparison (gain/coherence)."""
import glob, json, numpy as np, xarray as xr, pandas as pd
from proto import *
from scipy.signal import detrend

T0, T1 = np.datetime64("2019-06-30T12:00"), np.datetime64("2019-07-31T12:00")
LBINS = np.geomspace(30e3, 3000e3, 40)                 # wavelength bins (m)
LC = np.sqrt(LBINS[1:] * LBINS[:-1])

def seg_spec(a, dx):
    """a: (nseg, n) -> one-sided PSD (units^2 per cycle/m) with Hann taper, and wavelengths."""
    n = a.shape[-1]; w = np.hanning(n)
    a = detrend(a, axis=-1) * w
    F = np.fft.rfft(a, axis=-1); k = np.fft.rfftfreq(n, dx)
    psd = 2 * dx / (n * np.sum(w**2) / n) * np.abs(F) ** 2 / n
    return k[1:], psd[..., 1:]

class Acc:
    def __init__(s): s.num = np.zeros(len(LC)); s.den = np.zeros(len(LC))
    def add(s, k, psd):
        lam = 1 / k; b = np.digitize(lam, LBINS) - 1; ok = (b >= 0) & (b < len(LC))
        p = psd.reshape(-1, psd.shape[-1]).mean(0) if psd.ndim > 1 else psd
        nseg = psd.reshape(-1, psd.shape[-1]).shape[0]
        np.add.at(s.num, b[ok], p[ok] * nseg); np.add.at(s.den, b[ok], nseg)
    def get(s): return np.where(s.den > 0, s.num / np.maximum(s.den, 1), np.nan)

def runs(mask, n):
    """Start indices of non-overlapping runs of length n of True in 1D mask."""
    out = []; i = 0; m = len(mask)
    while i <= m - n:
        if mask[i:i + n].all(): out.append(i); i += n
        else: i += 1
    return out

def model_daily(member):
    root = K.DATA_ROOTS["v2"]; g = K.load_grid(member, root)
    files = sorted(glob.glob(f"{root}/{member}/*_3h_icemod_*.nc"))
    U, V, A, tb = [], [], [], []
    for f in files:
        with xr.open_dataset(f) as ds:
            b = ds.time_counter_bounds.values; sel = np.nonzero((b[:, 0] >= T0) & (b[:, 1] <= T1))[0]
            if not sel.size: continue
            U.append(np.nan_to_num(ds.sivelu[sel].values.astype("f8"))); V.append(np.nan_to_num(ds.sivelv[sel].values.astype("f8")))
            A.append(ds.siconc[sel].values.astype("f8")); tb.append(b[sel])
    U, V, A = np.concatenate(U), np.concatenate(V), np.concatenate(A)
    assert U.shape[0] == 31 * 8, U.shape
    d = lambda X: X.reshape(31, 8, *X.shape[1:]).mean(1)
    return g, d(U), d(V), np.nan_to_num(d(A))

def model_spectra(member, seglen=2000e3):
    g, U, V, A = model_daily(member); dom = g["dom"]; ic = K.interior_cols(g)
    lat = dom.gphit.values; rows = np.nonzero((np.nanmedian(lat, 1) > -68) & (np.nanmedian(lat, 1) < -58))[0]
    ake, az = Acc(), Acc(); nseg = 0
    for t in range(31):
        u, v = U[t], V[t]
        uT = 0.5 * (u + np.roll(u, 1, 1)); vT = 0.5 * (v + np.vstack([v[:1], v[:-1]]))
        z = K.vorticity_f(u, v, g)
        ice = (A[t] > K.ICE_MIN) & g["tmask"]
        iceF = ice & np.roll(ice, -1, 1) & np.vstack([ice[1:], ice[-1:]]) & np.roll(np.vstack([ice[1:], ice[-1:]]), -1, 1)
        for j in rows:
            dx = np.median(g["e1t"][j]); n = int(round(seglen / dx))
            cols = np.arange(lat.shape[1])[ic]
            m = iceF[j, ic]
            for s in runs(m, n):
                cc = cols[s:s + n]
                k, p1 = seg_spec(uT[j, cc][None], dx); _, p2 = seg_spec(vT[j, cc][None], dx); ake.add(k, p1 + p2)
                _, pz = seg_spec(z[j, cc][None], dx); az.add(k, pz); nseg += 1
    return dict(ke=ake.get(), zeta=az.get(), nseg=nseg, dx=float(np.median(g["e1t"][rows])))

# ---------------- OSI455 ----------------
OSI = "/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/merged/2019"
def osi_day(day):
    f = f"{OSI}/{day:%m}/ice_drift_sh_ease2-750_cdr-v1p0_24h-{day:%Y%m%d}1200.nc"
    d = xr.open_dataset(f)
    lon0, lat0 = d.lon.values, d.lat.values; lon1, lat1 = d.lon1.values[0], d.lat1.values[0]
    P0, P1 = xyz(lon0, lat0), xyz(lon1, lat1); bx, by = polar_basis(lon0, lat0)
    T = (d.t1.values[0] - d.t0.values[0]) / np.timedelta64(1, "s")
    ux = R * np.sum((P1 - P0) * bx, -1) / T; uy = R * np.sum((P1 - P0) * by, -1) / T
    fl = d.status_flag.values[0]; ok = np.isin(fl, (20, 30)) & np.isfinite(ux)
    sig = d.uncert_dX_and_dY.values[0] * 1e3 / 86400
    return np.where(ok, ux, np.nan), np.where(ok, uy, np.nan), np.where(ok, sig, np.nan), lon0, lat0

def osi_spectra(model_sample=None, nseg=16, nmc=10, rng=np.random.default_rng(0)):
    dx = 75e3; ao, an, am, ac = Acc(), Acc(), Acc(), Acc(); azo = Acc(); azm = Acc(); count = 0
    days = pd.date_range("2019-07-01", "2019-07-31")
    for t, day in enumerate(days):
        ux, uy, sig, lon, lat = osi_day(day)
        valid = np.isfinite(ux)
        if model_sample is not None:
            mx, my = model_sample[t]; valid &= np.isfinite(mx)
        for axis in (0, 1):
            UX, UY, SG, VL = (a if axis == 1 else a.T for a in (ux, uy, sig, valid))
            if model_sample is not None: MX, MY = (a if axis == 1 else a.T for a in (mx, my))
            for j in range(UX.shape[0]):
                for s in runs(VL[j], nseg):
                    sl = slice(s, s + nseg)
                    k, p = seg_spec(np.stack([UX[j, sl], UY[j, sl]]), dx); ao.add(k, p.sum(0)[None]); count += 1
                    pn = 0
                    for _ in range(nmc):
                        _, q = seg_spec(np.stack([rng.normal(0, SG[j, sl]), rng.normal(0, SG[j, sl])]), dx); pn = pn + q.sum(0)
                    an.add(k, (pn / nmc)[None])
                    if model_sample is not None:
                        _, pm = seg_spec(np.stack([MX[j, sl], MY[j, sl]]), dx); am.add(k, pm.sum(0)[None])
                        n = nseg; w = np.hanning(n)
                        Fo = np.fft.rfft(detrend(np.stack([UX[j, sl], UY[j, sl]]), axis=-1) * w, axis=-1)[:, 1:]
                        Fm = np.fft.rfft(detrend(np.stack([MX[j, sl], MY[j, sl]]), axis=-1) * w, axis=-1)[:, 1:]
                        ac.add(k, np.real(np.sum(Fo * np.conj(Fm), 0))[None] * 2 * dx / (n * np.sum(w**2)))
    out = dict(obs=ao.get(), noise=an.get(), nseg=count)
    if model_sample is not None: out.update(model=am.get(), cross=ac.get())
    return out

def orca025_at_osi():
    """ORCA025 daily (12-12) velocity, polar frame, sampled at OSI nodes by nearest T point; ice-masked."""
    g, U, V, A = model_daily("ORCA025"); dom = g["dom"]; ax = model_axes(dom)
    from scipy.spatial import cKDTree
    xt, yt = ease_fwd(dom.glamt.values, dom.gphit.values); tree = cKDTree(np.c_[xt.ravel(), yt.ravel()])
    b1 = block_grid(1); dd, ii = tree.query(np.c_[b1["X"].ravel(), b1["Y"].ravel()])
    far = dd > 15e3
    out = []
    for t in range(31):
        ux, uy = model_to_polar(U[t], V[t], dom, ax)
        ice = (A[t] > K.ICE_MIN) & g["tmask"]
        sx = np.where(ice.ravel()[ii] & ~far, ux.ravel()[ii], np.nan).reshape(144, 144)
        sy = np.where(ice.ravel()[ii] & ~far, uy.ravel()[ii], np.nan).reshape(144, 144)
        out.append((sx, sy))
    return out

if __name__ == "__main__":
    res = {"lambda_km": (LC / 1e3).tolist()}
    for m in ("ORCA2", "ORCA1", "ORCA05", "ORCA025"):
        r = model_spectra(m); res[m] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items()}
        print(m, "segments", r["nseg"], "dx", r["dx"])
    samp = orca025_at_osi()
    r = osi_spectra(samp); res["OSI455"] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items()}
    print("OSI segments", r["nseg"])
    json.dump(res, open("spectra.json", "w"))
