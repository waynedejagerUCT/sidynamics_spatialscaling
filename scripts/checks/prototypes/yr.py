# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import numpy as np, xarray as xr
B="/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/merged/2019"
y=xr.open_dataset(f"{B}/ice_drift_sh_ease2-750_cdr-v1p0_24h-2019_v001.nc")
d=xr.open_dataset(f"{B}/07/ice_drift_sh_ease2-750_cdr-v1p0_24h-201907151200.nc")
yy=y.sel(time=d.time.values[0])
for v in ("dX","dY","status_flag","uncert_dX_and_dY"):
    a=yy[v].values; b=d[v].values[0]; m=np.isfinite(a)&np.isfinite(b)
    print(v, "max abs diff", np.nanmax(abs(a[m].astype(float)-b[m].astype(float))), "nan mismatch", (np.isfinite(a)!=np.isfinite(b)).sum())
print(y.attrs.get('history'), y.attrs.get('product_id'))
t=y.time.values; dd=np.diff(t)/np.timedelta64(1,'D'); print("gaps",np.unique(dd,return_counts=True))
