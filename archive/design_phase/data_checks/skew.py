# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
# Corner-skew coverage check, 15-30 Jul 2019 (data check, not pipeline code)
import glob, json, datetime as dt, numpy as np, netCDF4 as nc, pyproj
from scipy.ndimage import label
CUT=[1,2,3]; NB={150:2,225:3,300:4}; COV=0.75
def cellskew(T0,T1,V):
    c=lambda A:[A[:-1,:-1],A[1:,:-1],A[:-1,1:],A[1:,1:]]
    ok=np.logical_and.reduce(c(V))
    s0=np.max(c(T0),0)-np.min(c(T0),0); s1=np.max(c(T1),0)-np.min(c(T1),0)
    return ok, np.where(ok,np.maximum(s0,s1)/3600.,np.nan)
def clust(hi):   # mean size of 4-connected clusters of high-skew cells
    lab,n=label(hi); return (hi.sum()/n) if n else 0.
out={}
# ---------- OSI455_single ----------
fs=[f for f in sorted(glob.glob('/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/single_sensor/2019/07/*.nc')) if 15<=int(f[-9:-7])<=30]
S=[];cells={c:0 for c in [0]+CUT};boxes={L:{c:0 for c in [0]+CUT} for L in NB};cl={c:[] for c in CUT}; maps={}
for f in fs:
    d=nc.Dataset(f); fl=d['status_flag'][0].filled(-1); V=np.isin(fl,[20,30])
    T0=d['t0'][0].filled(np.nan); T1=d['t1'][0].filled(np.nan)
    dur=(T1-T0)/3600.; V&=np.isfinite(dur)&(dur>=18)&(dur<=30)
    ok,sk=cellskew(T0,T1,V); S.append(sk[ok]); cells[0]+=ok.sum()
    if f.endswith('201907201200.nc'): maps['single']=sk
    for c in CUT:
        keep=ok&(sk<=c); cells[c]+=keep.sum(); cl[c].append(clust(ok&(sk>c)))
    for L,n in NB.items():
        H,W=(ok.shape[0]//n)*n,(ok.shape[1]//n)*n
        for c in [0]+CUT:
            keep=(ok if c==0 else ok&(sk<=c))[:H,:W].reshape(H//n,n,W//n,n).mean((1,3))
            boxes[L][c]+=int((keep>=COV).sum())
S=np.concatenate(S)
out['single']=dict(files=len(fs),cells=int(cells[0]),pct=[round(float(np.percentile(S,p)),3) for p in (50,75,90,95,99,100)],
   gt={c:round(float(np.mean(S>c))*100,2) for c in [0.5]+CUT},cells_lost={c:round(100*(1-cells[c]/cells[0]),2) for c in CUT},
   boxes={L:{'kept_baseline':boxes[L][0],**{f'lost_{c}h':round(100*(1-boxes[L][c]/boxes[L][0]),2) for c in CUT}} for L in NB},
   mean_cluster_cells={c:round(float(np.mean(cl[c])),2) for c in CUT})
print('single',json.dumps(out['single']))
# ---------- raw S2S, 6-20 h pairs, flag 0 ----------
laea=pyproj.Transformer.from_crs('EPSG:4326','+proj=laea +lat_0=-90 +lon_0=0 +datum=WGS84 +units=m',always_xy=True)
w0=dt.datetime(2019,7,15,tzinfo=dt.timezone.utc).timestamp(); w1=dt.datetime(2019,7,31,tzinfo=dt.timezone.utc).timestamp()
S2=[];c2={c:0 for c in [0]+CUT};b2={L:{c:0 for c in [0]+CUT} for L in NB};nf=0;cl2={c:[] for c in CUT}
ebox=None
for f in sorted(glob.glob('/home/waynedj/Data/seaicedrift/osisaf/S2S/2019/07/*/*.nc')):
    d=nc.Dataset(f)
    ts=lambda s: dt.datetime.strptime(s,'%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=dt.timezone.utc).timestamp()
    b0,b1=ts(d.start_date_and_time),ts(d.end_date_and_time)
    if not (w0<=b1<w1): continue
    fl=d['flag'][0].filled(-1); t0=d['t0'][0]; t1=d['t1'][0]
    T0=t0.filled(0).astype(float)+b0; T1=t1.filled(0).astype(float)+b1
    V=(fl==0)&~np.ma.getmaskarray(t0)&~np.ma.getmaskarray(t1)
    dur=(T1-T0)/3600.; V&=(dur>=6)&(dur<=20)
    if V.sum()<4: continue
    ok,sk=cellskew(T0,T1,V)
    if not ok.any(): continue
    nf+=1; S2.append(sk[ok]); c2[0]+=ok.sum()
    for c in CUT: c2[c]+=(ok&(sk<=c)).sum(); cl2[c].append(clust(ok&(sk>c)))
    # boxes: S2S cell centres -> EASE2 75 km cell index -> box; coverage = n_valid_S2S_cells*62.5^2 / box area
    if ebox is None:
        la=d['lat'][:]; lo=d['lon'][:]; lac=(la[:-1,:-1]+la[1:,1:])/2; loc=np.degrees(np.angle((np.exp(1j*np.radians(lo[:-1,:-1]))+np.exp(1j*np.radians(lo[1:,1:])))/2))
        x,y=laea.transform(loc,lac); ex=np.floor((x+5400e3)/75e3).astype(int); ey=np.floor((5400e3-y)/75e3).astype(int); ebox=(ex,ey)
    ex,ey=ebox
    for L,n in NB.items():
        key=(ey//n)*1000+(ex//n); area=(n*75.)**2
        for c in [0]+CUT:
            keep=ok if c==0 else ok&(sk<=c)
            u,cnt=np.unique(key[keep],return_counts=True); b2[L][c]+=int((cnt*62.5**2/area>=COV).sum())
S2=np.concatenate(S2)
out['raw_s2s']=dict(files=nf,cells=int(c2[0]),pct=[round(float(np.percentile(S2,p)),3) for p in (50,75,90,95,99,100)],
   gt={c:round(float(np.mean(S2>c))*100,3) for c in [0.5]+CUT},cells_lost={c:round(100*(1-c2[c]/c2[0]),3) for c in CUT},
   boxes={L:{'kept_baseline':b2[L][0],**{f'lost_{c}h':round(100*(1-b2[L][c]/max(b2[L][0],1)),3) for c in CUT}} for L in NB},
   mean_cluster_cells={c:round(float(np.mean(cl2[c])),2) for c in CUT})
print('raw_s2s',json.dumps(out['raw_s2s']))
json.dump(out,open('/tmp/claude-1000/-home-waynedj-Projects-sidynamics-spatialscaling/cb81100e-ec62-4027-a0d5-e5a09dfbbb2c/scratchpad/tw/skew.json','w'))
np.save('/tmp/claude-1000/-home-waynedj-Projects-sidynamics-spatialscaling/cb81100e-ec62-4027-a0d5-e5a09dfbbb2c/scratchpad/tw/skew_single_0720.npy',maps['single'])
np.save('/tmp/claude-1000/-home-waynedj-Projects-sidynamics-spatialscaling/cb81100e-ec62-4027-a0d5-e5a09dfbbb2c/scratchpad/tw/skew_single_all.npy',S); np.save('/tmp/claude-1000/-home-waynedj-Projects-sidynamics-spatialscaling/cb81100e-ec62-4027-a0d5-e5a09dfbbb2c/scratchpad/tw/skew_s2s_all.npy',S2)
