# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""Spectra and coherence on common EASE2 grids, July 2019 daily (12-12 UTC) means.
(1) Models on a 25 km EASE2 grid (conservative remap): KE and vorticity PSD per member; coherence and gain of each
    member vs ORCA025 (same forcing -> where coherence drops, the coarser member stops resolving the forced field).
(2) OSI455 on its 75 km grid vs ORCA025 remapped to 75 km boxes: PSD, white-noise PSD from stated sigma, coherence."""
import json, numpy as np, pandas as pd
from proto import *
from spectra import model_daily, osi_day, runs, LBINS, LC
from scipy.signal import detrend

def grid_L(L):
    """EASE2 node grid with spacing L (m), aligned with the OSI455 lattice edges (+-5400 km)."""
    n = int(round(10800e3 / L)); x = -5400e3 + L * (np.arange(n) + 0.5); y = -x
    X, Y = np.meshgrid(x, y); lon, lat = ease_inv(X, Y)
    return dict(x=x, y=y, X=X, Y=Y, lon=lon, lat=lat, L=L)

def psd_pair(a, b, dx):
    """a, b: (ncomp, n) -> PSD of a, PSD of b, real cross-spectrum (sum over components), k."""
    n = a.shape[-1]; w = np.hanning(n); s = 2 * dx / np.sum(w**2)
    Fa = np.fft.rfft(detrend(a, axis=-1) * w, axis=-1)[:, 1:]; Fb = np.fft.rfft(detrend(b, axis=-1) * w, axis=-1)[:, 1:]
    k = np.fft.rfftfreq(n, dx)[1:]
    return s * np.sum(abs(Fa)**2, 0), s * np.sum(abs(Fb)**2, 0), s * np.real(np.sum(Fa * np.conj(Fb), 0)), k

class Acc:
    def __init__(s, keys): s.d = {k: np.zeros(len(LC)) for k in keys}; s.n = np.zeros(len(LC))
    def add(s, k, **p):
        b = np.digitize(1 / k, LBINS) - 1; ok = (b >= 0) & (b < len(LC))
        for key, v in p.items(): np.add.at(s.d[key], b[ok], v[ok])
        np.add.at(s.n, b[ok], 1)
    def get(s): return {k: (v / np.maximum(s.n, 1)).tolist() for k, v in s.d.items()} | {"n": s.n.tolist()}

NSUB = {"ORCA2": 16, "ORCA1": 8, "ORCA05": 4, "ORCA025": 2}
def remapped_daily(member, bg):
    g, U, V, A = model_daily(member); dom = g["dom"]; ax = model_axes(dom); ic = K.interior_cols(g)
    sub = model_subcells(g, NSUB[member]); out = []
    for t in range(31):
        ux, uy = model_to_polar(U[t], V[t], dom, ax)
        ice = ((A[t] > K.ICE_MIN) & g["tmask"])[:, ic]
        vals = np.stack([np.where(ice, ux[:, ic], np.nan), np.where(ice, uy[:, ic], np.nan)])
        mean, cov = remap_model(vals, g, bg, NSUB[member], 0.9, sub)
        out.append(mean)
    return np.array(out)        # (31, 2, ny, nx)

def zeta_grid(mean, bg):
    from test_ops import grad_on_grid
    inv, _, _ = grad_on_grid(mean, bg); return inv["zeta"]

if __name__ == "__main__":
    res = {"lambda_km": (LC / 1e3).tolist()}
    # ---- (1) models on 25 km ----
    bg = grid_L(25e3); bg["k"] = None
    M = {m: remapped_daily(m, bg) for m in ("ORCA025", "ORCA05", "ORCA1", "ORCA2")}
    print("remapped", {m: v.shape for m, v in M.items()})
    nseg = 64; dx = 25e3
    lat_ok = (bg["lat"] < -55) & (bg["lat"] > -72)
    for m in ("ORCA025", "ORCA05", "ORCA1", "ORCA2"):
        acc = Acc(["P", "Pref", "C", "Pz"])
        for t in range(31):
            ref = M["ORCA025"][t]; mm = M[m][t]
            valid = np.isfinite(ref[0]) & np.isfinite(mm[0]) & lat_ok
            for axis in (0, 1):
                R_ = ref if axis == 1 else ref.transpose(0, 2, 1); Mm = mm if axis == 1 else mm.transpose(0, 2, 1)
                VL = valid if axis == 1 else valid.T
                for j in range(VL.shape[0]):
                    for s in runs(VL[j], nseg):
                        sl = slice(s, s + nseg)
                        pa, pb, c, k = psd_pair(Mm[:, j, sl], R_[:, j, sl], dx)
                        acc.add(k, P=pa, Pref=pb, C=c, Pz=pa * (2 * np.pi * k) ** 2)
        res[m] = acc.get(); print(m, "segments", int(max(res[m]["n"])))
    # ---- (2) OSI455 vs ORCA025 on 75 km ----
    b75 = grid_L(75e3)
    M75 = remapped_daily("ORCA025", b75)
    acc = Acc(["Po", "Pm", "C", "Pn"]); rng = np.random.default_rng(0); nseg = 16; dx = 75e3
    for t, day in enumerate(pd.date_range("2019-07-01", "2019-07-31")):
        ux, uy, sig, _, _ = osi_day(day); O = np.stack([ux, uy]); Mm = M75[t]
        valid = np.isfinite(ux) & np.isfinite(Mm[0])
        for axis in (0, 1):
            Oa = O if axis == 1 else O.transpose(0, 2, 1); Ma = Mm if axis == 1 else Mm.transpose(0, 2, 1)
            VL = valid if axis == 1 else valid.T; SG = sig if axis == 1 else sig.T
            for j in range(VL.shape[0]):
                for s in runs(VL[j], nseg):
                    sl = slice(s, s + nseg)
                    po, pm, c, k = psd_pair(Oa[:, j, sl], Ma[:, j, sl], dx)
                    pn = np.mean([psd_pair(rng.normal(0, SG[j, sl], (2, nseg)), Ma[:, j, sl], dx)[0] for _ in range(10)], 0)
                    acc.add(k, Po=po, Pm=pm, C=c, Pn=pn)
    res["OSI455_vs_ORCA025_75km"] = acc.get(); print("OSI segments", int(max(res["OSI455_vs_ORCA025_75km"]["n"])))
    json.dump(res, open("spectra2.json", "w"))
