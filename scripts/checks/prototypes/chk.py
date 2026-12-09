# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import numpy as np, xarray as xr
from proto import *
d=xr.open_dataset("/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/merged/2019/07/ice_drift_sh_ease2-750_cdr-v1p0_24h-201907151200.nc")
print("yc first/last", d.yc.values[[0,-1]]*1e3, OSI_Y[[0,-1]], "xc", np.allclose(d.xc.values*1e3, OSI_X))
# polar basis vs projection axes: move 1 km along polar x at lon=120, lat=-65 and check projected dx
for lon,lat in [(120,-65),(-45,-70),(0,-60)]:
    bx,by=polar_basis(np.array(lon),np.array(lat)); p=xyz(np.array(lon),np.array(lat))
    q=p+bx*1e3/R; q/=np.linalg.norm(q); ql=np.arctan2(q[1],q[0])/D2R; qa=np.arcsin(q[2])/D2R
    x0,y0=ease_fwd(lon,lat); x1,y1=ease_fwd(ql,qa); print(lon,lat,"step along polar x ->", round(x1-x0,2), round(y1-y0,2))
# OSI dX (projected) vs physical displacement from endpoints
dX=d.dX.values[0]; dY=d.dY.values[0]; m=(d.status_flag.values[0]>=20)
lon0,lat0=d.lon.values,d.lat.values; lon1,lat1=d.lon1.values[0],d.lat1.values[0]
P0=xyz(lon0,lat0); P1=xyz(lon1,lat1); bx,by=polar_basis(lon0,lat0)
chord=P1-P0; phys_x=R*np.sum(chord*bx,-1)/1e3; phys_y=R*np.sum(chord*by,-1)/1e3
r=np.hypot(dX,dY)[m]; rp=np.hypot(phys_x,phys_y)[m]
print("|proj|/|phys| pct", np.percentile(r/rp,[1,50,99]), "angle diff deg pct", np.percentile(np.degrees(np.angle((dX+1j*dY)[m]/(phys_x+1j*phys_y)[m])),[1,50,99]))
