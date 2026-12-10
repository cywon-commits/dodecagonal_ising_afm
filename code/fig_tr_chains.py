import sys, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from tr import *
from tr_protected import analyse
OUT=sys.argv[1] if len(sys.argv)>1 else '.'
t=load()['approx']; r=analyse(t); prob=r['prob']
c0=t.P.mean(0); R=11.0
segL=[];colL=[];seg1=[]
for (i,j,dx,dy),b in t.bid.items():
    for sh in [np.zeros(2)]+[a*t.M[:,0]+c*t.M[:,1] for a in (-1,0,1) for c in (-1,0,1) if (a,c)!=(0,0)]:
        p=t.P[i]+sh
        if np.linalg.norm(p-c0)<R:
            q=p+np.array([dx,dy])
            if t.btype[b]=='1': seg1.append([p-c0,q-c0])
            else: segL.append([p-c0,q-c0]); colL.append(prob.get(b,0.0))
fig,ax=plt.subplots(figsize=(6.2,5.6))
lc=LineCollection(segL,array=np.array(colL),cmap='viridis_r',linewidths=1.6,clim=(0,1)); ax.add_collection(lc)
ax.add_collection(LineCollection(seg1,colors='#D55E00',linewidths=3.2,capstyle='round'))
cb=fig.colorbar(lc,ax=ax,fraction=0.045,pad=0.02); cb.set_label('probability that a tile edge is frustrated')
ax.plot([],[],color='#D55E00',lw=3.2,label='core contact (always antiparallel)'); ax.legend(frameon=False,fontsize=9,loc='upper center',bbox_to_anchor=(0.5,0.02))
ax.set_xlim(-R*0.8,R*0.8); ax.set_ylim(-R*0.8,R*0.8); ax.set_aspect('equal'); ax.axis('off')
fig.savefig(f'{OUT}/fig_tr_chains.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_tr_chains.png',dpi=130,bbox_inches='tight')
