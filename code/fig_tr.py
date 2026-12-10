import json, sys, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT=sys.argv[1] if len(sys.argv)>1 else '.'
d=json.load(open('tr_kw.json')); S0=math.log(4421)/19
sty={'AF,AF r=0':('#D55E00','-',r'AF$_\lambda$, $J_1=0$'),'AF,AF r=0.5':('#E69F00','-',r'AF$_\lambda$, AF$_1$, $r=0.5$'),
     'AF,AF r=1':('#009E73','-',r'AF$_\lambda$, AF$_1$, $r=1$'),'AF,AF r=2':('#56B4E9','-',r'AF$_\lambda$, AF$_1$, $r=2$'),
     'AF,FM r=1':('#0072B2','--',r'AF$_\lambda$, FM$_1$, $r=1$'),'FM,AF r=2':('#CC79A7','-.',r'FM$_\lambda$, AF$_1$, $r=2$')}
fig,ax=plt.subplots(figsize=(5.8,4.1))
for lab,rows in d.items():
    K=np.array([x['K'] for x in rows]); dr=np.array([x['dem']-np.mean(x['psi'][1:]) for x in rows]); c,ls,l=sty[lab]
    ax.plot(1/K,dr,color=c,ls=ls,lw=2,label=l)
ax.axhline(S0,color='k',lw=1); ax.text(2.45,S0+0.012,r'tiling entropy $\geq \ln 4421/19$',fontsize=8,ha='right')
ax.set_xlim(0.33,2.5); ax.set_ylim(0,1.0); ax.set_xlabel(r'$k_{\mathrm{B}}T/|J_\lambda|$'); ax.set_ylabel(r'$\Delta\psi$ per vertex (demixed $-$ random tiling)')
ax.legend(frameon=False,fontsize=8)
fig.savefig(f'{OUT}/fig_tr_stability.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_tr_stability.png',dpi=130,bbox_inches='tight')
