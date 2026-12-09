# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import sys, glob, numpy as np, xarray as xr
D=sys.argv[1]; M=sys.argv[2]
fs=sorted(glob.glob(f"{D}/*/*_sh_*.nc"))
print("n files",len(fs))
g=xr.open_dataset(fs[0]); gm=xr.open_dataset(sorted(glob.glob(f"{M}/2019/07/*20190701*.nc"))[0])
print("grid identical to merged:", np.array_equal(g.xc,gm.xc), np.array_equal(g.yc,gm.yc), float(abs(g.lat-gm.lat).max()))
print("xc range", float(g.xc.min()), float(g.xc.max()), "dx", float(g.xc[1]-g.xc[0]))
for mon in range(1,13):
    fl=[]; un={}; dur=[]; h0=[]; h1=[]; ok=0; miss=0
    for f in [f for f in fs if f"-2019{mon:02d}" in f]:
        ds=xr.open_dataset(f, decode_times=False)
        s=ds.status_flag.values[0]; fl.append(s)
        v=np.isfinite(ds.dX.values[0])
        t0=ds.t0.values[0][v]; t1=ds.t1.values[0][v]
        dur.append((t1-t0)/3600); h0.append((t0%86400)/3600); h1.append((t1%86400)/3600)
        for k in (20,21,30):
            m=s==k; un.setdefault(k,[]).append(ds.uncert_dX_and_dY.values[0][m])
        tb=ds.time_bnds.values[0]
    fl=np.concatenate([x.ravel() for x in fl]); dur=np.concatenate(dur); h0=np.concatenate(h0); h1=np.concatenate(h1)
    vec=np.isin(fl,[20,21,22,23,24,25,30]); nv=vec.sum()
    pct={k:100*(fl==k).sum()/max(nv,1) for k in (20,21,22,23,24,25,30)}
    u={k:(np.round(np.nanpercentile(np.concatenate(un[k]),[5,50,95]),1) if np.concatenate(un[k]).size else None) for k in un}
    print(f"{mon:02d} vec/day={nv/len([f for f in fs if f'-2019{mon:02d}' in f]):.0f} "+" ".join(f"f{k}={v:.0f}%" for k,v in pct.items() if v>0.5),
          f"| dur h p5/50/95={np.round(np.percentile(dur,[5,50,95]),1) if dur.size else '-'} t0h={np.round(np.percentile(h0,[5,50,95]),1) if h0.size else '-'} t1h={np.round(np.percentile(h1,[5,50,95]),1) if h1.size else '-'} | unc5/50/95 {u}")
