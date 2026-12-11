# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import glob, json, re, numpy as np, netCDF4 as nc, datetime as dt
W0=dt.datetime(2019,7,15); W1=dt.datetime(2019,7,31)   # t1 in [15 Jul 00, 31 Jul 00)
def ts(x): return x.timestamp()
w0,w1=dt.datetime(2019,7,15,tzinfo=dt.timezone.utc).timestamp(),dt.datetime(2019,7,31,tzinfo=dt.timezone.utc).timestamp()
E78=dt.datetime(1978,1,1,tzinfo=dt.timezone.utc).timestamp()
def osi(pat,flags):
    T0=[];T1=[];nf=0
    for f in sorted(glob.glob(pat)):
        day=int(re.search(r'201907(\d\d)1200',f).group(1))
        if not 15<=day<=30: continue
        d=nc.Dataset(f); fl=d['status_flag'][0].filled(-1)
        m=np.isin(fl,flags)&~np.ma.getmaskarray(d['t0'][0])
        T0.append(d['t0'][0][m].data+E78); T1.append(d['t1'][0][m].data+E78); nf+=1
    return np.concatenate(T0),np.concatenate(T1),nf
def s2s():
    T0=[];T1=[];nf=0
    for f in sorted(glob.glob('/home/waynedj/Data/seaicedrift/osisaf/S2S/2019/07/*/*.nc')):
        d=nc.Dataset(f)
        b0=dt.datetime.strptime(d.start_date_and_time,'%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=dt.timezone.utc).timestamp()
        b1=dt.datetime.strptime(d.end_date_and_time,'%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=dt.timezone.utc).timestamp()
        fl=d['flag'][0].filled(-1); t0=d['t0'][0]; t1=d['t1'][0]
        m=np.isin(fl,[0,13,17])&~np.ma.getmaskarray(t0)&~np.ma.getmaskarray(t1)
        if not m.any(): continue
        a0=t0[m].data.astype(float)+b0; a1=t1[m].data.astype(float)+b1
        k=(a1>=w0)&(a1<w1)
        if k.any(): T0.append(a0[k]);T1.append(a1[k]);nf+=1
    return np.concatenate(T0),np.concatenate(T1),nf
def tod(x): return ((x%86400)/3600.)
def bx(v):
    p=np.percentile(v,[0,5,25,50,75,95,100]); return [round(float(q),2) for q in p]
out={}
def add(name,T0,T1,nf):
    D=(T1-T0)/3600.
    out[name]=dict(n=int(len(T0)),files=nf,t0=bx(tod(T0)),t1=bx(tod(T1)),dur=bx(D),
      t1r=bx((T1-(T0//86400)*86400)/3600.), f48=round(float(np.mean((T1-(T0//86400)*86400)/3600.>48)),4))
    print(name,out[name])
T0,T1,nf=osi('/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/merged/2019/07/*.nc',[20,21,30]); add('merged',T0,T1,nf)
T0,T1,nf=osi('/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/single_sensor/2019/07/*.nc',[20,21,30]); add('single',T0,T1,nf)
S0,S1,nf=s2s(); D=(S1-S0)/3600.
print('s2s pixel-duration range',D.min(),D.max())
for lab,k in [('s2s_all',np.ones_like(D,bool)),('s2s_lt6',D<6),('s2s_6_20',(D>=6)&(D<=20)),('s2s_gt20',D>20)]:
    add(lab,S0[k],S1[k],nf)
json.dump(out,open('/tmp/claude-1000/-home-waynedj-Projects-sidynamics-spatialscaling/cb81100e-ec62-4027-a0d5-e5a09dfbbb2c/scratchpad/tw/stats2.json','w'),indent=1)
