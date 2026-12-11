# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import sys, glob, numpy as np, xarray as xr, warnings; warnings.filterwarnings("ignore")
D=sys.argv[1]; M=sys.argv[2]
fs=sorted(glob.glob(f"{D}/*/*_sh_*.nc"))
row=[]
for f in fs:
    d=f.split('24h-')[1][:8]
    if d[4:6] not in ('03','04','10','11'): continue
    ds=xr.open_dataset(f,decode_times=False); n=int(np.isfinite(ds.dX.values).sum())
    s=ds.status_flag.values; row.append(f"{d[4:]}:{n}")
print(" ".join(row))
# compare with merged on July
dd=[];dm=[];sx=[]
for f in [f for f in fs if '-201907' in f]:
    d=f.split('24h-')[1][:8]; fm=glob.glob(f"{M}/2019/07/*{d}1200.nc")[0]
    a=xr.open_dataset(f); b=xr.open_dataset(fm)
    m=(a.status_flag.values==30)&(b.status_flag.values==30)
    dd.append(np.c_[a.dX.values[m],a.dY.values[m]]); dm.append(np.c_[b.dX.values[m],b.dY.values[m]])
    sx.append(b.uncert_dX_and_dY.values[m])
dd=np.vstack(dd); dm=np.vstack(dm)
diff=dd-dm
print("July nominal-in-both n=",len(dd)," corr dX,dY=",[round(np.corrcoef(dd[:,i],dm[:,i])[0,1],3) for i in (0,1)],
      " rms diff km=",np.round(np.sqrt((diff**2).mean(0)),2)," bias=",np.round(diff.mean(0),2),
      " merged unc median=",round(float(np.median(np.concatenate(sx))),2))
ds=xr.open_dataset(fs[200],decode_times=False); print(fs[200].split('/')[-1], "time_bnds h-of-day:", (ds.time_bnds.values%86400)/3600)
