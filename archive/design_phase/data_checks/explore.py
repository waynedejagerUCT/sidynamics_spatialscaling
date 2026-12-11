# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import glob, numpy as np, netCDF4 as nc, datetime as dt, collections
base='/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/'
E=dt.datetime(1978,1,1)
for prod,pat in [('merged','merged/2019/07/*_24h-2019072[0]1200.nc'),('single','single_sensor/2019/07/*_24h-2019072[0]1200.nc')]:
    f=glob.glob(base+pat)[0]; d=nc.Dataset(f)
    fl=d['status_flag'][0].filled(-1); t0=d['t0'][0]; t1=d['t1'][0]
    print(prod, collections.Counter(fl.ravel().tolist()))
    for g in sorted(set(fl.ravel().tolist())):
        m=(fl==g)&~np.ma.getmaskarray(t0)
        if m.sum()==0: continue
        h0=((t0[m]-d['time_bnds'][0,0])/3600.); h1=((t1[m]-d['time_bnds'][0,0])/3600.)
        print(' flag',g,m.sum(),'t0 h rel 12UTC d-1: %.1f..%.1f med %.1f'%(h0.min(),h0.max(),np.median(h0)),' t1: %.1f..%.1f med %.1f'%(h1.min(),h1.max(),np.median(h1)))
