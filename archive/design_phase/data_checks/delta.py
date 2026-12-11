# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
# Timing-gap (delta) check, OSI455_single, 15-30 Jul 2019 (data check, throwaway)
import glob, json, numpy as np, netCDF4 as nc, pyproj
D='/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/single_sensor/2019/07/'
fs={int(f[-9:-7]):f for f in sorted(glob.glob(D+'*.nc'))}
P=pyproj.Transformer.from_crs('EPSG:4326','+proj=laea +lat_0=-90 +lon_0=0 +datum=WGS84 +units=km',always_xy=True)

def load(f):
    d=nc.Dataset(f); g=lambda v: d[v][0].filled(np.nan).astype(float)
    fl=d['status_flag'][0].filled(-1); T0,T1=g('t0'),g('t1')
    dur=(T1-T0)/3600.; V=np.isin(fl,[20,30])&np.isfinite(dur)&(dur>=18)&(dur<=30)
    x,y=np.meshgrid(d['xc'][:],d['yc'][:])
    x1,y1=P.transform(g('lon1'),g('lat1'))
    # seam flag per cell (skew>3 h), then per node: touches any seam cell
    c=lambda A:[A[:-1,:-1],A[1:,:-1],A[:-1,1:],A[1:,1:]]
    ok=np.logical_and.reduce(c(V))
    sk=np.maximum(np.max(c(T0),0)-np.min(c(T0),0),np.max(c(T1),0)-np.min(c(T1),0))/3600.
    seamc=ok&(sk>3); seamn=np.zeros(V.shape,bool)
    for a,b in [(0,0),(1,0),(0,1),(1,1)]: seamn[a:a+seamc.shape[0],b:b+seamc.shape[1]]|=seamc
    return dict(T0=T0,T1=T1,V=V,x=x,y=y,x1=x1,y1=y1,dur=dur,seamc=seamc,seamn=seamn,xc=d['xc'][:].astype(float),yc=d['yc'][:].astype(float))

A=[];As=[];B=[];Bs=[];Bp=[];maps=None
for n in range(15,30):
    a,b=load(fs[n]),load(fs[n+1])
    # (a) same node
    m=a['V']&b['V']; da=(b['T0']-a['T1'])/3600.
    A.append(da[m]); As.append((a['seamn']|b['seamn'])[m])
    # (b) at vector end position, bilinear t0 of file n+1 from 4 valid nodes
    xc,yc=b['xc'],b['yc']; dx=xc[1]-xc[0]; dy=yc[1]-yc[0]   # dy<0
    fi=(a['x1']-xc[0])/dx; fj=(a['y1']-yc[0])/dy
    src=a['V']&np.isfinite(fi)&np.isfinite(fj)
    i0=np.floor(np.where(src,fi,0)).astype(int); j0=np.floor(np.where(src,fj,0)).astype(int)
    src&=(i0>=0)&(j0>=0)&(i0<len(xc)-1)&(j0<len(yc)-1)
    i0c,j0c=np.clip(i0,0,len(xc)-2),np.clip(j0,0,len(yc)-2)
    w=fi-i0c; v=fj-j0c
    nodes=[(j0c,i0c,(1-w)*(1-v)),(j0c,i0c+1,w*(1-v)),(j0c+1,i0c,(1-w)*v),(j0c+1,i0c+1,w*v)]
    allv=src.copy(); t0i=np.zeros_like(fi)
    for J,I,W in nodes: allv&=b['V'][J,I]; t0i+=W*np.nan_to_num(b['T0'][J,I])
    db=(t0i-a['T1'])/3600.
    seam=a['seamn']|b['seamc'][j0c,i0c]
    disp=np.hypot(a['x1']-a['x'],a['y1']-a['y']); spd=disp/a['dur']   # km/h
    B.append(db[allv]); Bs.append(seam[allv]); Bp.append((spd*np.abs(db))[allv])
    if n==19: maps=dict(da=np.where(m,da,np.nan),db=np.where(allv,db,np.nan),seam=a['seamn'],
                        x=a['x'],y=a['y'],lost=int((src&~allv).sum()),src=int(src.sum()))
def st(x):
    x=np.asarray(x); ax=np.abs(x)
    return dict(n=int(x.size),median=round(float(np.median(x)),3),p5=round(float(np.percentile(x,5)),3),p95=round(float(np.percentile(x,95)),3),
        p1=round(float(np.percentile(x,1)),3),p99=round(float(np.percentile(x,99)),3),absmax=round(float(ax.max()),3) if x.size else None,
        exact0=round(100*float(np.mean(ax<1/60)),2),**{f'gt{c}h':round(100*float(np.mean(ax>c)),2) for c in (0.5,1,3)})
A,As,B,Bs,Bp=map(np.concatenate,(A,As,B,Bs,Bp))
out={'a_same_node':{'all':st(A),'offseam':st(A[~As]),'seam':st(A[As])},
     'b_end_position':{'all':st(B),'offseam':st(B[~Bs]),'seam':st(B[Bs])},
     'pos_err_km':{k:dict(median=round(float(np.median(v)),2),p95=round(float(np.percentile(v,95)),2),p99=round(float(np.percentile(v,99)),2),max=round(float(v.max()),2))
                   for k,v in [('all',Bp),('offseam',Bp[~Bs]),('seam',Bp[Bs])]},
     'map_pair_19_20':{'lost_to_invalid_nodes':maps['lost'],'sources':maps['src']}}
print(json.dumps(out,indent=1)); json.dump(out,open('delta.json','w'))
np.savez('delta_map.npz',**{k:v for k,v in maps.items() if isinstance(v,np.ndarray)})
