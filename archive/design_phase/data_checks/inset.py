# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
exec(open("dense2.py").read().split("cases={")[0])
# (a) day-1 tensor: inset polygon (bilinear positions+velocities) vs corner polygon, at midpoint geometry
def poly_tensor(a,J,I,pts):
    xm=(a['x']+np.nan_to_num(a['x1']))/2; ym=(a['y']+np.nan_to_num(a['y1']))/2
    u=np.nan_to_num((a['x1']-a['x'])*1e3/a['T']); v=np.nan_to_num((a['y1']-a['y'])*1e3/a['T'])
    X=[];Y=[];U=[];Vv=[]
    for (w,s) in pts:
        W=np.full(J.size,w);S=np.full(J.size,s)
        X.append(interp(xm,W,S,I,J));Y.append(interp(ym,W,S,I,J));U.append(interp(u,W,S,I,J));Vv.append(interp(v,W,S,I,J))
    return derived(tensor(X,Y,U,Vv))
sq=lambda f:[(f,f),(1-f,f),(1-f,1-f),(f,1-f)]
print('(a) day-1 tensor, inset vs corner polygon (single, 16 files)')
dif={};ref={}
for n in range(15,31):
    a=load(fs[n],True); Va,_=valid(a); okc=np.logical_and.reduce(c4(Va))&(a['sk']<=3); J,I=np.nonzero(okc)
    t0=poly_tensor(a,J,I,sq(0))
    for f in (0.25,0.4,0.45):
        t=poly_tensor(a,J,I,sq(f))
        for k in t: dif.setdefault((f,k),[]).append(t[k]-t0[k]); ref.setdefault(k,[]).append(t0[k])
for (f,k),d in dif.items():
    d=np.concatenate(d); r=np.concatenate(ref[k])
    print(f'  inset {f:.2f}-{1-f:.2f} {k:6s} rms diff / rms signal = {np.sqrt(np.mean(d**2))/np.sqrt(np.mean(r**2)):.2e}, max |diff| / rms = {np.abs(d).max()/np.sqrt(np.mean(r**2)):.2e}')
# (b) loss vs inset size
print('(b) polygon loss per link vs inset (4-node rule)')
for f in (0,0.1,0.25,0.33,0.4,0.45):
    tot=ok=0
    for n in range(15,30):
        a,b=load(fs[n],True),load(fs[n+1],True); Va,_=valid(a); Vb,skb=valid(b)
        dx=np.nan_to_num(a['x1']-a['x']); dy=np.nan_to_num(a['y1']-a['y'])
        okc=np.logical_and.reduce(c4(Va))&(a['sk']<=3); J,I=np.nonzero(okc); xc,yc=a['xc'],a['yc']; allok=np.ones(J.size,bool)
        for (w,v) in sq(f):
            W=np.full(J.size,w);V=np.full(J.size,v)
            allok&=surv(b,Vb,skb,xc[I]+w*(xc[1]-xc[0])+interp(dx,W,V,I,J),yc[J]+v*(yc[1]-yc[0])+interp(dy,W,V,I,J),False)
        tot+=J.size; ok+=allok.sum()
    print(f'  inset {f:.2f}-{1-f:.2f} (side {75*(1-2*f):4.1f} km): lost {100*(1-ok/tot):5.1f}%/link, survive 4 links {100*(ok/tot)**4:3.0f}%')
