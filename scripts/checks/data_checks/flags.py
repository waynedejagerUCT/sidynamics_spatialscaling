# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import glob, numpy as np, netCDF4 as nc, collections
B='/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/'
def files(kind, months):
    out=[]
    for m in months: out+=sorted(glob.glob(B+f'{kind}/2019/{m:02d}/*_24h-2019{m:02d}*1200.nc'))
    return out
from scipy.ndimage import uniform_filter
res={}
for kind in ('merged','single_sensor'):
    cnt=collections.Counter(); sig=collections.defaultdict(list); dev=collections.defaultdict(list); devn=collections.defaultdict(list)
    cells={'2030':0,'202130':0,'20212230':0}
    for f in files(kind, range(4,10)):
        d=nc.Dataset(f); fl=d['status_flag'][0].filled(-1); u=d['uncert_dX_and_dY'][0].filled(np.nan)
        dx=d['dX'][0].filled(np.nan); dy=d['dY'][0].filled(np.nan)
        for g in (20,21,22,30):
            m=fl==g; cnt[g]+=int(m.sum()); sig[g].append(u[m])
        # deviation from mean of 8 valid satellite neighbours (flags 20,21,30), needs >=6 neighbours
        val=np.isin(fl,[20,21,30])
        X=np.where(val,dx,0.); Y=np.where(val,dy,0.); V=val.astype(float)
        k=np.ones((3,3)); k[1,1]=0
        from scipy.signal import convolve2d
        n=convolve2d(V,k,mode='same'); sx=convolve2d(X,k,mode='same'); sy=convolve2d(Y,k,mode='same')
        ok=n>=6
        mx=np.where(ok,sx/np.maximum(n,1),np.nan); my=np.where(ok,sy/np.maximum(n,1),np.nan)
        dd=np.hypot(dx-mx,dy-my)
        for g in (20,21,30):
            m=(fl==g)&ok; dev[g].append(dd[m])
        # four-corner cells
        def nc4(a): return int((a[:-1,:-1]&a[1:,:-1]&a[:-1,1:]&a[1:,1:]).sum())
        cells['2030']+=nc4(np.isin(fl,[20,30])); cells['202130']+=nc4(np.isin(fl,[20,21,30])); cells['20212230']+=nc4(np.isin(fl,[20,21,22,30]))
    tot=sum(cnt.values())
    print('\n==',kind,'Apr-Sep 2019; vectors by flag (of 20/21/22/30):',{g:(c,round(100*c/tot,1)) for g,c in sorted(cnt.items())})
    for g in sorted(sig):
        s=np.concatenate(sig[g]); s=s[np.isfinite(s)]
        if len(s): print(f' flag {g} sigma km: median {np.median(s):.2f} p5 {np.percentile(s,5):.2f} p95 {np.percentile(s,95):.2f}  distinct(top) ',collections.Counter(np.round(s,2).tolist()).most_common(4))
    for g in sorted(dev):
        s=np.concatenate(dev[g]); print(f' flag {g} |v - mean(8 nbrs)| km: median {np.median(s):.2f} p90 {np.percentile(s,90):.2f} n {len(s)}')
    print(' four-corner cells:',cells, ' gain from adding 21: %.1f%%'%(100*(cells['202130']/cells['2030']-1)))
