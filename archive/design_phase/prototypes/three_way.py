# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""Three-way coherence on the EASE2 75 km grid, 14-31 Jul 2019, matched ~24 h windows:
OSI455 (12-12 UTC), S2S pairs starting and ending within +-1.5 h of 12 UTC (box-averaged into 75 km boxes),
ORCA025 (12-12 mean, conservative 75 km boxes)."""
import numpy as np, pandas as pd, json
from proto import *
from spectra import osi_day, runs, LC
from spectra2 import psd_pair, Acc, grid_L, remapped_daily
import s2s_coh as S                         # reuses S2S reader (loads ORCA025 3 h records too; acceptable)

b75 = grid_L(75e3); M = remapped_daily("ORCA025", b75)        # index t = day-of-July - 1
acc = Acc(["Po", "Ps", "Pm", "Cos", "Com", "Csm"]); used = 0
for day in pd.date_range("2019-07-14", "2019-07-31"):
    t = day.day - 1; ws, we = day - pd.Timedelta("1D") + pd.Timedelta("12h"), day + pd.Timedelta("12h")
    cand = [p for p in S.pairs if abs((p[0] - ws).total_seconds()) <= 5400 and abs((p[1] - we).total_seconds()) <= 5400]
    if not cand: continue
    sx, sy, n = np.zeros((144, 144)), np.zeros((144, 144)), np.zeros((144, 144))
    for (t0, t1, f) in cand:                       # average all qualifying pairs into the 75 km boxes
        ox, oy = S.obs(f); T = (t1 - t0).total_seconds(); ok = np.isfinite(ox)
        xe, ye = ease_fwd(S.lon0[ok], S.lat0[ok])
        ix = np.floor((xe + 5400e3) / 75e3).astype(int); iy = np.floor((5400e3 - ye) / 75e3).astype(int)
        np.add.at(sx, (iy, ix), ox[ok] / T); np.add.at(sy, (iy, ix), oy[ok] / T); np.add.at(n, (iy, ix), 1)
    Sv = np.stack([np.where(n > 0, sx / np.maximum(n, 1), np.nan), np.where(n > 0, sy / np.maximum(n, 1), np.nan)])
    ux, uy, _, _, _ = osi_day(day); O = np.stack([ux, uy]); Mm = M[t]; used += 1
    valid = np.isfinite(O[0]) & np.isfinite(Sv[0]) & np.isfinite(Mm[0])
    for axis in (0, 1):
        tr = (lambda a: a) if axis == 1 else (lambda a: a.transpose(0, 2, 1))
        Oa, Sa, Ma = tr(O), tr(Sv), tr(Mm); VL = valid if axis == 1 else valid.T
        for j in range(VL.shape[0]):
            for s in runs(VL[j], 12):
                sl = slice(s, s + 12)
                po, ps_, cos_, k = psd_pair(Oa[:, j, sl], Sa[:, j, sl], 75e3)
                _, pm, com, _ = psd_pair(Oa[:, j, sl], Ma[:, j, sl], 75e3)
                _, _, csm, _ = psd_pair(Sa[:, j, sl], Ma[:, j, sl], 75e3)
                acc.add(k, Po=po, Ps=ps_, Pm=pm, Cos=cos_, Com=com, Csm=csm)
r = acc.get(); print("days", used, "segments", int(max(r["n"])))
print("  lam   coh(OSI,S2S) coh(OSI,M) coh(S2S,M)   P_osi/P_m  P_s2s/P_m")
for i, l in enumerate(LC / 1e3):
    if r["n"][i]:
        c = lambda a, b, x: r[x][i] / np.sqrt(r[a][i] * r[b][i])
        print(f"{l:6.0f}   {c('Po','Ps','Cos'):6.2f}      {c('Po','Pm','Com'):6.2f}     {c('Ps','Pm','Csm'):6.2f}      {r['Po'][i]/r['Pm'][i]:6.2f}   {r['Ps'][i]/r['Pm'][i]:6.2f}")
json.dump(r, open("three_way.json", "w"))
