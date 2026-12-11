# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import glob, numpy as np, netCDF4 as nc
from scipy.signal import convolve2d
B='/home/waynedj/Data/seaicedrift/osisaf/OSI455/south/single_sensor/2019/0[4-9]/*.nc'
k=np.ones((3,3)); k[1,1]=0; D=[];nb=[];nb30=[]
for f in sorted(glob.glob(B)):
    d=nc.Dataset(f); fl=d['status_flag'][0].filled(-1); dx=d['dX'][0].filled(np.nan); dy=d['dY'][0].filled(np.nan)
    val=np.isin(fl,[20,21,30]); V=val.astype(float)
    n=convolve2d(V,k,mode='same'); mx=convolve2d(np.where(val,dx,0),k,mode='same')/np.maximum(n,1); my=convolve2d(np.where(val,dy,0),k,mode='same')/np.maximum(n,1)
    n21=convolve2d((fl==21).astype(float),k,mode='same')
    m=(fl==21)&(n>=6); D.append(np.hypot(dx-mx,dy-my)[m]); nb.append(n21[fl==21]); nb30.append(n21[fl==30])
D=np.concatenate(D); print('flag21 deviation hist (km bins 0-2-4-6-8-9-10-12):',np.histogram(D,[0,2,4,6,8,9,10,12,50])[0])
nb=np.concatenate(nb); nb30=np.concatenate(nb30)
print('mean # flag-21 neighbours: around a 21 vector %.2f, around a 30 vector %.2f'%(nb.mean(),nb30.mean()))
