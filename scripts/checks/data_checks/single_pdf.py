# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import glob, json, numpy as np, netCDF4 as nc, collections
from scipy import stats
fs=sorted(glob.glob('/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/single_sensor/2019/*/*.nc'))
D=[];mon=[];fl_all=collections.Counter();nf=0
for f in fs:
    d=nc.Dataset(f); fl=d['status_flag'][0].filled(-1)
    t0=d['t0'][0]; t1=d['t1'][0]
    m=np.isin(fl,[20,21,30])&~np.ma.getmaskarray(t0)&~np.ma.getmaskarray(t1)
    if m.any():
        nf+=1; x=(t1[m].data-t0[m].data)/3600.; D.append(x); mon+= [int(f.split('/')[-2])]*len(x)
    for v,c in zip(*np.unique(fl[m],return_counts=True)): fl_all[int(v)]+=int(c)
D=np.concatenate(D); mon=np.array(mon)
print('files with vectors',nf,'of',len(fs),'n',len(D),'flags',dict(fl_all))
print('months',dict(collections.Counter(mon.tolist())))
q=lambda p: float(np.percentile(D,p))
st=dict(n=int(len(D)),files=nf,nfiles=len(fs),mean=float(D.mean()),median=q(50),sd=float(D.std(ddof=1)),
  p=[q(p) for p in (0,0.5,1,2.5,5,25,50,75,95,97.5,99,99.5,100)],
  skew=float(stats.skew(D)),kurt=float(stats.kurtosis(D)),
  mad=float(stats.median_abs_deviation(D,scale='normal')),
  bowley=float((q(75)+q(25)-2*q(50))/(q(75)-q(25))),
  kelly=float((q(90)+q(10)-2*q(50))/(q(90)-q(10))))
# fraction outside Gaussian with same mean/sd
for k in (2,3,4): st[f'gt{k}sd_obs']=float(np.mean(np.abs(D-D.mean())>k*D.std())); st[f'gt{k}sd_gauss']=float(2*stats.norm.sf(k))
st['dagostino_p']=float(stats.normaltest(D).pvalue)
rng=np.random.default_rng(0); sub=rng.choice(D,5000,replace=False)
st['shapiro5000_p']=float(stats.shapiro(sub).pvalue)
# distinct values -> discreteness check
u,c=np.unique(np.round(D*60).astype(int),return_counts=True)
top=np.argsort(c)[::-1][:15]; st['top_minutes']=[[int(u[i]),int(c[i])] for i in top]
st['n_distinct_min']=int(len(u))
# histogram 0.1 h bins on 10–40 h
e=np.arange(10,40.05,0.1); h,_=np.histogram(D,e); st['hist_edges']=[round(x,2) for x in e]; st['hist']=h.tolist()
kde=stats.gaussian_kde(D[rng.choice(len(D),min(len(D),200000),replace=False)],bw_method=0.05); xs=np.arange(10,40.01,0.05)
st['kde_x']=[round(x,2) for x in xs]; st['kde']=[float(v) for v in kde(xs)]
for mm in sorted(set(mon.tolist())):
    x=D[mon==mm]; st.setdefault('monthly',{})[mm]=[int(len(x)),float(x.mean()),float(np.median(x)),float(stats.skew(x)),float(np.percentile(x,2.5)),float(np.percentile(x,97.5))]
json.dump(st,open('/tmp/claude-1000/-home-waynedj-Projects-sidynamics-spatialscaling/cb81100e-ec62-4027-a0d5-e5a09dfbbb2c/scratchpad/tw/single_pdf.json','w'))
print({k:v for k,v in st.items() if k not in('hist','hist_edges','kde','kde_x')})
