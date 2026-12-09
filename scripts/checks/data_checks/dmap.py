# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
m=np.load('delta_map.npz'); x,y=m['x'],m['y']
fig,ax0=plt.subplots(figsize=(8,7)); ax=[ax0]
v=m['db']; s=ax[0].scatter(x[np.isfinite(v)],y[np.isfinite(v)],c=v[np.isfinite(v)],cmap='RdBu_r',vmin=-1,vmax=1,s=14,marker='s')
sm=m['seam']&np.isfinite(v); ax[0].scatter(x[sm],y[sm],facecolors='none',edgecolors='k',s=30,marker='s',lw=.6,label='seam node (skew > 3 h)')
ax[0].scatter(x[np.isnan(v)&np.isfinite(m['da'])],y[np.isnan(v)&np.isfinite(m['da'])],c='0.8',s=6,marker='s',label='chain ends (invalid node at end position)')
plt.colorbar(s,ax=ax[0],label='δ (h) = t0(file n+1) at end position − t1(file n)'); ax[0].set_aspect('equal'); ax[0].legend(loc='lower left',fontsize=8)
ax[0].set_title('Chain-realistic δ at start node, files 19→20 Jul 2019\n(same-node δ is exactly 0 everywhere)'); ax[0].set_xlabel('x (km)'); ax[0].set_ylabel('y (km)')
plt.tight_layout(); plt.savefig('delta_map.png',dpi=110)
