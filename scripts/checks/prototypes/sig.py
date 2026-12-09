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

root = K.DATA_ROOTS["v2"]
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
#{L: {k: float(np.sqrt(np.mean(v))) for k, v in s.items()} for L, s in stats.items()}, sig=out, unconv=float(unconv)),

