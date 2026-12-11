# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import numpy as np, xarray as xr, glob, pandas as pd
B="/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/merged"
y=xr.open_dataset(f"{B}/2019/ice_drift_sh_ease2-750_cdr-v1p0_24h-2019_v001.nc")
yt=y.time.values; print("year file first/last", yt[0], yt[-1]); print("YEAR FILE", dict(y.sizes), list(y.data_vars)[:20])
files=sorted(glob.glob(f"{B}/2019/0[3-9]/*.nc"))+sorted(glob.glob(f"{B}/2019/10/*.nc"))
print(len(files))
ds=xr.open_dataset(files[100])
print(ds.xc.values[:3], ds.xc.values[-1], ds.time.values, ds.time_bnds.values)
print("t0 range", np.nanmin(ds.t0.values), np.nanmax(ds.t0.values), " t1 range", np.nanmin(ds.t1.values), np.nanmax(ds.t1.values))
dt=(ds.t1-ds.t0).values.ravel()/np.timedelta64(1,'h'); dt=dt[np.isfinite(dt)]
print("dt hours pct", np.percentile(dt,[0,5,25,50,75,95,100]))
# check dX/dY are grid-axis: compare to lat1/lon1 projected
from pyproj import Transformer
tr=Transformer.from_crs("EPSG:4326","EPSG:6932",always_xy=True)
x1,y1=tr.transform(ds.lon1.values[0],ds.lat1.values[0]); x0,y0=tr.transform(ds.lon.values,ds.lat.values)
m=np.isfinite(ds.dX.values[0])
print("dX vs proj diff km: max", np.nanmax(abs((x1-x0)/1e3-ds.dX.values[0])[m]), np.nanmax(abs((y1-y0)/1e3-ds.dY.values[0])[m]))
X,Y=np.meshgrid(ds.xc.values,ds.yc.values); print("xc vs proj(lon,lat)", np.nanmax(abs(X-x0/1e3)), np.nanmax(abs(Y-y0/1e3)))
# flags and uncertainty over season
fl=[];unc=[];dts=[]
for f in files:
    d=xr.open_dataset(f)
    s=d.status_flag.values[0]; fl.append(np.bincount(s[s>=0].astype(int).ravel(),minlength=31))
    u=d.uncert_dX_and_dY.values[0]; unc.append(u[(s>=20)&np.isfinite(u)])
    tt=(d.t1-d.t0).values[0]/np.timedelta64(1,'h'); dts.append(tt[s>=20])
fl=np.sum(fl,0); print("flag counts", {i:int(c) for i,c in enumerate(fl) if c})
U=np.concatenate(unc); print("uncert km (flag>=20) pct", np.percentile(U,[5,25,50,75,95]))
for k in (20,21,22,23,24,25,30): pass
D=np.concatenate(dts); print("window hours (flag>=20) pct",np.percentile(D,[0,1,5,50,95,99,100]))
# per-flag uncertainty
d=xr.open_mfdataset(files,combine='by_coords',data_vars='minimal')
s=d.status_flag.values; u=d.uncert_dX_and_dY.values
for k in (20,21,22,23,24,25,30):
    sel=u[s==k]; 
    if sel.size: print("flag",k,"n",sel.size,"unc median",np.nanmedian(sel), "p95", np.nanpercentile(sel,95))
sp=np.hypot(d.dX.values,d.dY.values)[s>=20]; print("disp km/day pct", np.nanpercentile(sp,[5,50,95]))
