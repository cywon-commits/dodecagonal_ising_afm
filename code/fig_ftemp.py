import json, sys, math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=sys.argv[1] if len(sys.argv)>1 else '.'
d=json.load(open('tstar.json')); K=np.array(d['K']); T=1/K
f=np.array(json.load(open('ferro.json')))
xs=1-1/(1+math.sqrt(3)/2)
fig,ax=plt.subplots(figsize=(5.6,4.0))
ax.plot(T,np.array(d['sep'])-np.array(d['qc']),color='#D55E00',lw=2,label='AFM: triangular + square')
ax.plot(T,np.array(d['sgt'])-np.array(d['qc']),color='#0072B2',lw=2,ls='--',label=r'AFM: $\sigma$ + triangular')
ax.plot(1/f[:,0],f[:,2],color='#009E73',lw=2,ls='-.',label='FM: triangular + square')
ax.plot(T,(2*xs-(2*math.sqrt(3)-3)/16*4/(2+math.sqrt(3)))*np.tanh(K)**4,color='0.5',lw=1,ls=':',label=r'$\Delta N_{ss}\tanh^4K$')
ax.axhline(0.12,color='k',lw=1); ax.text(3.6,0.128,'random-tiling entropy 0.12',fontsize=8,ha='right')
ax.set_xlim(0.4,3.7); ax.set_ylim(0,0.5); ax.set_xlabel(r'$k_{\mathrm{B}}T/J$'); ax.set_ylabel(r'$\Delta\psi$ per vertex (competitor $-$ dodecagonal)')
ax.legend(frameon=False,fontsize=8)
fig.savefig(f'{OUT}/fig_stability.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_stability.png',dpi=130,bbox_inches='tight')
