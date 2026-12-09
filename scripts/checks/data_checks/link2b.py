# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
exec(open("inset.py").read().split("sq=lambda")[0])
sq=lambda f:[(f,f),(1-f,f),(1-f,1-f),(f,1-f)]
# link 2: polygons seeded in valid day-n cells, advected by day-n bilinear field, then tensor from day n+1 file
# at the vertices' positions (midpoint geometry, bilinear d* from day n+1 nodes). Compare inset sizes on common survivors.
F=[0,0.25,0.4,0.45]; T={f:{k:[] for k in ('zeta','div','shear')} for f in F}; N={f:[] for f in F}; POS=[]; D1={k:[] for k in ('zeta','div','shear')}
for n in range(15,30):
    a,b=load(fs[n],True),load(fs[n+1],True); Va,_=valid(a); Vb,skb=valid(b)
    dxa=np.nan_to_num(a['x1']-a['x']); dya=np.nan_to_num(a['y1']-a['y'])
    xmb=np.nan_to_num(b['x1']-b['x']); ymb=np.nan_to_num(b['y1']-b['y'])
    okc=np.logical_and.reduce(c4(Va))&(a['sk']<=3); J,I=np.nonzero(okc); xc,yc=a['xc'],a['yc']
    keep=np.ones(J.size,bool); res={}
    for f in F:
        X=[];Y=[];U=[];V=[];ok=np.ones(J.size,bool)
        for (w,v) in sq(f):
            W=np.full(J.size,w);S=np.full(J.size,v)
            x=xc[I]+w*(xc[1]-xc[0])+interp(dxa,W,S,I,J); y=yc[J]+v*(yc[1]-yc[0])+interp(dya,W,S,I,J)
            ww,vv,i0,j0,fin=stencil(b,x,y); ok&=surv(b,Vb,skb,x,y,False)
            ddx=interp(xmb,ww,vv,i0,j0); ddy=interp(ymb,ww,vv,i0,j0); TT=interp(np.nan_to_num(b['T']),ww,vv,i0,j0)
            X.append(x+ddx/2);Y.append(y+ddy/2);U.append(ddx*1e3/np.where(TT>0,TT,np.nan));V.append(ddy*1e3/np.where(TT>0,TT,np.nan))
            if f==0.4 and (w,v)==(0.4,0.4): pos=(ww,vv)
        res[f]=(derived(tensor(X,Y,U,V)),); keep&=ok
    d1=poly_tensor(a,J,I,sq(0))
    for k in D1: D1[k].append(d1[k][keep])
    for f in F:
        for k in T[f]: T[f][k].append(res[f][0][k][keep])
print('link 2 (day n+1 file), common surviving polygons; tensors in 1e-6 s^-1')
ref={k:np.concatenate(T[0][k]) for k in T[0]}
for f in F:
    for k in ('zeta','div','shear'):
        t=np.concatenate(T[f][k]); d=t-ref[k]
        print(f'  inset {f:.2f}: {k:5s} rms {np.sqrt(np.mean(t**2))*1e3:.3f}  p99|.| {np.percentile(np.abs(t),99)*1e3:.3f}  rms diff vs corners {np.sqrt(np.mean(d**2))*1e3:.3f}  corr {np.corrcoef(t,ref[k])[0,1]:.3f}')
print('  n polygons', ref['zeta'].size)

for k in D1:
    t=np.concatenate(D1[k]); print(f'  day-1 (link 1) same polygons {k:5s} rms {np.sqrt(np.mean(t**2))*1e3:.3f}  p99 {np.percentile(np.abs(t),99)*1e3:.3f}')
