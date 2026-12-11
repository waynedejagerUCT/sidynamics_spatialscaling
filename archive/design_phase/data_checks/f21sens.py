# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
# Flag-21 sensitivity, observation side only, 15-30 Jul 2019 (throwaway data check)
# main {20,21,30} vs {20,30}: coverage, chain survival, native-cell tensor stats (raw and noise-corrected)
import glob, json, numpy as np, netCDF4 as nc, pyproj
P=pyproj.Transformer.from_crs('EPSG:4326','+proj=laea +lat_0=-90 +lon_0=0 +datum=WGS84 +units=km',always_xy=True)
R='/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/'
NB={150:2,225:3,300:4}; rng=np.random.default_rng(0); ND=50
c4=lambda A:[A[:-1,:-1],A[:-1,1:],A[1:,1:],A[1:,:-1]]          # counter-clockwise in (x, y-down rows) -> fix sign below

def load(f,single):
    d=nc.Dataset(f); g=lambda v: d[v][0].filled(np.nan).astype(float)
    fl=d['status_flag'][0].filled(0); T0,T1=g('t0'),g('t1'); dur=(T1-T0)/3600.
    x,y=np.meshgrid(d['xc'][:].astype(float),d['yc'][:].astype(float)); x1,y1=P.transform(g('lon1'),g('lat1'))
    ok=np.isfinite(dur)&np.isfinite(x1)
    if single: ok&=(dur>=18)&(dur<=30)
    sk=np.maximum(np.max(c4(T0),0)-np.min(c4(T0),0),np.max(c4(T1),0)-np.min(c4(T1),0))/3600.
    return dict(fl=fl,ok=ok,x=x,y=y,x1=x1,y1=y1,T=dur*3600.,sig=g('uncert_dX_and_dY'),sk=np.nan_to_num(sk),
                xc=d['xc'][:].astype(float),yc=d['yc'][:].astype(float),T0=T0,dur=dur)

def tensor(X,Y,U,V):
    # Green's theorem, trapezoidal edges, polygon corners X[k] (4 arrays); returns ux,uy,vx,vy (1/s), area
    A=0.;ux=uy=vx=vy=0.
    for k in range(4):
        j=(k+1)%4; dx=X[j]-X[k]; dy=Y[j]-Y[k]; um=(U[k]+U[j])/2; vm=(V[k]+V[j])/2
        A=A+(X[k]*Y[j]-X[j]*Y[k])/2; ux=ux+um*dy; uy=uy-um*dx; vx=vx+vm*dy; vy=vy-vm*dx
    return ux/A,uy/A,vx/A,vy/A
def derived(t):
    ux,uy,vx,vy=t; return dict(zeta=vx-uy,div=ux+vy,shear=np.hypot(ux-vy,uy+vx))

def cells(D,valid,single):
    V=valid&D['ok']; okc=np.logical_and.reduce(c4(V))
    if single: okc&=D['sk']<=3
    n21=sum(c==21 for c in c4(D['fl'])).astype(int)*okc
    xm=(D['x']+D['x1'])/2; ym=(D['y']+D['y1'])/2; u=(D['x1']-D['x'])*1e3/D['T']; v=(D['y1']-D['y'])*1e3/D['T']
    t=derived(tensor(c4(xm),c4(ym),c4(u),c4(v)))
    # white-noise Monte Carlo of the tensor using stored sigma (km) per corner
    nv={k:np.zeros(okc.shape) for k in t}
    for _ in range(ND):
        ex=rng.standard_normal(u.shape)*D['sig']*1e3/D['T']; ey=rng.standard_normal(u.shape)*D['sig']*1e3/D['T']
        tn=derived(tensor(c4(xm),c4(ym),c4(np.nan_to_num(ex)),c4(np.nan_to_num(ey))))
        for k in t: nv[k]+=tn[k]**2/ND
    return okc,n21,t,nv

def boxes(okc):
    out={}
    for L,n in NB.items():
        H,W=(okc.shape[0]//n)*n,(okc.shape[1]//n)*n
        out[L]=int((okc[:H,:W].reshape(H//n,n,W//n,n).mean((1,3))>=0.75).sum())
    return out

def chainloss(a,b,valid):
    xc,yc=b['xc'],b['yc']; fi=(a['x1']-xc[0])/(xc[1]-xc[0]); fj=(a['y1']-yc[0])/(yc[1]-yc[0])
    src=np.isin(a['fl'],valid)&a['ok']&np.isfinite(fi)
    i0=np.clip(np.floor(np.nan_to_num(fi)).astype(int),0,len(xc)-2); j0=np.clip(np.floor(np.nan_to_num(fj)).astype(int),0,len(yc)-2)
    Vb=np.isin(b['fl'],valid)&b['ok']; sk=np.zeros(Vb.shape); sk[:-1,:-1]=b['sk']
    allv=src.copy()
    for J,I in [(j0,i0),(j0,i0+1),(j0+1,i0),(j0+1,i0+1)]: allv&=Vb[J,I]
    allv&=sk[j0,i0]<=3
    return int(src.sum()),int((src&~allv).sum())

res={}
for prod,single in [('single',True),('merged',False)]:
    fs={int(f[-9:-7]):f for f in sorted(glob.glob(R+('single_sensor' if single else 'merged')+'/2019/07/*.nc'))}
    acc={s:dict(cells=0,boxes={L:0 for L in NB},src=0,lost=0,vals={k:[] for k in ('zeta','div','shear')},
                nvar={k:[] for k in ('zeta','div','shear')},n21=[]) for s in ('main','no21')}
    for n in range(15,31):
        D=load(fs[n],single); Dn=load(fs[n+1],single) if n<30 else None
        for s,valid in [('main',[20,21,30]),('no21',[20,30])]:
            okc,n21,t,nv=cells(D,np.isin(D['fl'],valid),single); a=acc[s]
            a['cells']+=int(okc.sum()); a['n21'].append(n21[okc])
            for L,v in boxes(okc).items(): a['boxes'][L]+=v
            for k in t: a['vals'][k].append(t[k][okc]); a['nvar'][k].append(nv[k][okc])
            if Dn is not None:
                s_,l_=chainloss(D,Dn,valid); a['src']+=s_; a['lost']+=l_
    out={}
    for s,a in acc.items():
        n21=np.concatenate(a['n21']); r={'cells':a['cells'],'boxes':a['boxes'],'loss_per_link_%':round(100*a['lost']/a['src'],1),
            'survive_4_links_%':round(100*(1-a['lost']/a['src'])**4,1),'cells_with_f21_corner_%':round(100*float(np.mean(n21>0)),1)}
        for k in a['vals']:
            v=np.concatenate(a['vals'][k]); nv=np.concatenate(a['nvar'][k]); f=n21>0
            def rms(m): return float(np.sqrt(np.mean(v[m]**2)))*1e6
            def rmsc(m): return float(np.sqrt(max(np.mean(v[m]**2)-np.mean(nv[m]),0)))*1e6
            r[k]=dict(rms_all=round(rms(np.ones_like(f)),3),rms_corr_all=round(rmsc(np.ones_like(f)),3),
                      rms_noF21=round(rms(~f),3),rms_F21=round(rms(f),3) if f.any() else None,
                      rms_corr_noF21=round(rmsc(~f),3),rms_corr_F21=round(rmsc(f),3) if f.any() else None,
                      noise_rms_F21=round(float(np.sqrt(np.mean(nv[f])))*1e6,3) if f.any() else None,
                      noise_rms_noF21=round(float(np.sqrt(np.mean(nv[~f])))*1e6,3),
                      p99_all=round(float(np.percentile(np.abs(v),99))*1e6,3))
        out[s]=r
    res[prod]=out
print(json.dumps(res,indent=1)); json.dump(res,open('f21sens.json','w'))
