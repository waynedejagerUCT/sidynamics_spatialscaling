# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
# Does denser seeding reduce chain loss? OSI455_single, 15-30 Jul 2019, main set {20,21,30}, seam flag.
exec(open('f21sens.py').read().split("res={}")[0])
import glob
fs={int(f[-9:-7]):f for f in sorted(glob.glob(R+'single_sensor/2019/07/*.nc'))}
VAL=[20,21,30]
def valid(D):
    V=np.isin(D['fl'],VAL)&D['ok']; sk=np.zeros(V.shape); sk[:-1,:-1]=D['sk']; return V,sk
def stencil(D,x,y):
    xc,yc=D['xc'],D['yc']; fi=(x-xc[0])/(xc[1]-xc[0]); fj=(y-yc[0])/(yc[1]-yc[0])
    i0=np.clip(np.floor(np.nan_to_num(fi,nan=-9)).astype(int),0,len(xc)-2); j0=np.clip(np.floor(np.nan_to_num(fj,nan=-9)).astype(int),0,len(yc)-2)
    return fi-i0,fj-j0,i0,j0,np.isfinite(fi)
def interp(A,w,v,i0,j0): return (1-w)*(1-v)*A[j0,i0]+w*(1-v)*A[j0,i0+1]+(1-w)*v*A[j0+1,i0]+w*v*A[j0+1,i0+1]
res={}
for k in (1,2,4,8):
    tot=lost=lost_tri=0
    for n in range(15,30):
        a,b=load(fs[n],True),load(fs[n+1],True); Va,ska=valid(a); Vb,skb=valid(b)
        dx=np.nan_to_num(a['x1']-a['x']); dy=np.nan_to_num(a['y1']-a['y'])
        if k==1:   # seed at valid nodes (current design)
            m=Va; x0=a['x'][m]; y0=a['y'][m]; x1=x0+dx[m]; y1=y0+dy[m]
        else:      # k x k parcels inside each valid cell, displacement bilinear from that cell's 4 nodes
            okc=np.logical_and.reduce(c4(Va))&(a['sk']<=3); J,I=np.nonzero(okc)
            off=(np.arange(k)+0.5)/k; W,Vv=np.meshgrid(off,off); W=W.ravel()[None];Vv=Vv.ravel()[None]
            J=J[:,None];I=I[:,None]; xc,yc=a['xc'],a['yc']
            x0=(xc[I]+W*(xc[1]-xc[0])).ravel(); y0=(yc[J]+Vv*(yc[1]-yc[0])).ravel()
            Jb=np.broadcast_to(J,(J.shape[0],k*k)).ravel(); Ib=np.broadcast_to(I,(I.shape[0],k*k)).ravel()
            Wb=np.broadcast_to(W,(J.shape[0],k*k)).ravel(); Vb_=np.broadcast_to(Vv,(J.shape[0],k*k)).ravel()
            x1=x0+interp(dx,Wb,Vb_,Ib,Jb); y1=y0+interp(dy,Wb,Vb_,Ib,Jb)
        w,v,i0,j0,fin=stencil(b,x1,y1)
        nodes=np.stack([Vb[j0,i0],Vb[j0,i0+1],Vb[j0+1,i0],Vb[j0+1,i0+1]])   # 00,10,01,11
        ok4=nodes.all(0)&(skb[j0,i0]<=3)&fin
        # triangle relaxation: one invalid node, point in the triangle of the other three
        bad=~nodes; one=bad.sum(0)==1
        inT=np.select([bad[0],bad[1],bad[2],bad[3]],[w+v>=1, (1-w)+v>=1, w+(1-v)>=1, (1-w)+(1-v)>=1],False)
        okT=ok4|(one&inT&fin)
        tot+=x1.size; lost+=(~ok4).sum(); lost_tri+=(~okT).sum()
    res[k]=(round(100*lost/tot,1),round(100*lost_tri/tot,1),tot)
    print(f'k={k}x{k}: parcels {tot}, loss/link {100*lost/tot:.1f}% (4-node rule), {100*lost_tri/tot:.1f}% (3-node triangle allowed)')
