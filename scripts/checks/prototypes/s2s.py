# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import numpy as np, xarray as xr, glob, re, pandas as pd, collections
B="/home/waynedj/Data/seaicedrift/osisaf/S2S/2019/07"
files=sorted(glob.glob(f"{B}/*/*.nc")); print("n files",len(files))
rx=re.compile(r"_(\d{14})w_(\d{14})w\.nc")
st=[];en=[]
for f in files:
    a,b=rx.search(f).groups(); st.append(pd.Timestamp(a)); en.append(pd.Timestamp(b))
st=pd.DatetimeIndex(st); en=pd.DatetimeIndex(en); dt=(en-st)/pd.Timedelta('1h')
print("start range",st.min(),st.max(),"end range",en.min(),en.max())
print("interval h pct",np.percentile(dt,[0,5,25,50,75,95,100]))
h=np.histogram(dt,bins=[0,6,12,18,24,30,36,42,48,60,72,1e3]); print("hist",list(zip(h[1][:-1],h[0])))
print("unique starts",len(set(st)),"unique ends",len(set(en)))
print("pairs per end swath", collections.Counter(collections.Counter(en).values()))
# shapes and grids
shapes=collections.Counter(); xcs=set()
for f in files[::50]:
    d=xr.open_dataset(f,decode_times=False); shapes[tuple(d.driftX.shape[1:])]+=1; xcs.add((float(d.xc[0]),float(d.yc[0]),float(d.xc[1]-d.xc[0])))
print("shapes",shapes); print("grid origins/spacing",list(xcs)[:5])
d=xr.open_dataset(files[300],decode_times=False)
print(d.time.values,d.time_bnds.values, d.attrs['start_date_and_time'], d.attrs['end_date_and_time'])
t0=d.t0.values[0].astype(float); t1=d.t1.values[0].astype(float); fl=d.flag.values[0]
ok=fl==0
print("t0 offsets (h) nominal",np.nanpercentile(t0[ok]/3600,[0,50,100]),"t1",np.nanpercentile(t1[ok]/3600,[0,50,100]))
# check driftX against projection: need lat1? no end lat. check xc vs lat/lon
from pyproj import Transformer, CRS
crs=CRS.from_proj4(d.Polar_Stereographic_Grid.proj4_string)
tr=Transformer.from_crs("EPSG:4326",crs,always_xy=True)
x,y=tr.transform(d.lon.values,d.lat.values); X,Y=np.meshgrid(d.xc.values,d.yc.values)
print("xc vs proj km", np.nanmax(abs(X-x/1e3)), np.nanmax(abs(Y-y/1e3)), "spacing", d.xc.values[1]-d.xc.values[0], d.yc.values[1]-d.yc.values[0])
# flags + valid count across all
fc=collections.Counter(); nval=[]; durs=[]
for f in files[::5]:
    d=xr.open_dataset(f,decode_times=False); fl=d.flag.values[0]; fl=fl[fl!=-32767]
    fc.update(fl.ravel().tolist()); nval.append((d.flag.values[0]==0).sum())
    a=(d.t1.values[0].astype(float)); b=d.t0.values[0].astype(float)
print("flags",dict(sorted(fc.items()))); print("nominal vectors per file pct",np.percentile(nval,[5,50,95]))
print("vars",list(d.data_vars))
