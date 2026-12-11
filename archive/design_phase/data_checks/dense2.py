# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
exec(open("dense.py").read().split("res={}\nfor k")[0])
def surv(b,Vb,skb,x1,y1,tri):
    w,v,i0,j0,fin=stencil(b,x1,y1)
    nodes=np.stack([Vb[j0,i0],Vb[j0,i0+1],Vb[j0+1,i0],Vb[j0+1,i0+1]]); ok=nodes.all(0)&(skb[j0,i0]<=3)&fin
    if tri:
        bad=~nodes; inT=np.select([bad[0],bad[1],bad[2],bad[3]],[w+v>=1,(1-w)+v>=1,w+(1-v)>=1,(1-w)+(1-v)>=1],False)
        ok|=(bad.sum(0)==1)&inT&fin
    return ok
cases={'node polygon (cell corners)':[(0,0),(1,0),(1,1),(0,1)],'inset polygon 0.25-0.75':[(.25,.25),(.75,.25),(.75,.75),(.25,.75)],
       'parcel at cell centre':[(.5,.5)]}
for tri in (False,True):
  for name,pts in cases.items():
    tot=ok=0
    for n in range(15,30):
        a,b=load(fs[n],True),load(fs[n+1],True); Va,ska=valid(a); Vb,skb=valid(b)
        dx=np.nan_to_num(a['x1']-a['x']); dy=np.nan_to_num(a['y1']-a['y'])
        okc=np.logical_and.reduce(c4(Va))&(a['sk']<=3); J,I=np.nonzero(okc); xc,yc=a['xc'],a['yc']
        allok=np.ones(J.size,bool)
        for (w,v) in pts:
            x0=xc[I]+w*(xc[1]-xc[0]); y0=yc[J]+v*(yc[1]-yc[0])
            W=np.full(J.size,w); V=np.full(J.size,v)
            allok&=surv(b,Vb,skb,x0+interp(dx,W,V,I,J),y0+interp(dy,W,V,I,J),tri)
        tot+=J.size; ok+=allok.sum()
    print(f"{'3-node triangles' if tri else '4-node rule':17s} {name:30s} lost per link {100*(1-ok/tot):5.1f}%   survive 4 links {100*(ok/tot)**4:4.0f}%")
