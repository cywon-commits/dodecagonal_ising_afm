import json, sys, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT=sys.argv[1] if len(sys.argv)>1 else '.'
S0=math.log(4421)/19
ph=json.load(open('tr_phase.json')); rr=json.load(open('tr_r.json'))
fig,ax=plt.subplots(1,2,figsize=(9.6,3.7))
r=np.array([x['r'] for x in rr]); dE=np.array([x['dE'] for x in rr]); dEa=np.array([x['dE_approx'] for x in rr])
ax[0].plot(r,dE,color='#D55E00',lw=2,label='random tiling (8 samples)'); ax[0].plot(r,dEa,color='#0072B2',lw=1.2,ls='--',label='approximant')
ax[0].set_xlabel(r'$r=J_1/J_\lambda$'); ax[0].set_ylabel(r'$\Delta e/J_\lambda$ (tiling $-$ demixed)'); ax[0].set_xlim(0,1.5); ax[0].set_ylim(0,0.25); ax[0].legend(frameon=False,fontsize=8); ax[0].set_title('(a) ground-state energy cost',fontsize=10)
rp=np.array([x['r'] for x in ph]); Tp=np.array([x['Tstar'] for x in ph]); ds=np.mean([x['ds'] for x in ph])
m=r<=1.0; Tf=dE[m]/(S0+ds)
ax[1].fill_between(r[m],0,Tf,color='#D55E00',alpha=0.15,lw=0)
ax[1].plot(r[m],Tf,color='0.4',lw=1.2,ls=':',label=r'$\Delta e/(s_{\rm conf}+\Delta s_{\rm spin})$')
ax[1].plot(rp,Tp,'o',color='#D55E00',ms=5,label='exact free energies')
ax[1].text(0.22,0.18,'demixing favoured',fontsize=9); ax[1].text(0.85,0.55,'random tiling stable',fontsize=9)
ax[1].set_xlabel(r'$r=J_1/J_\lambda$'); ax[1].set_ylabel(r'$k_{\mathrm{B}}T/J_\lambda$'); ax[1].set_xlim(0,1.5); ax[1].set_ylim(0,0.9); ax[1].legend(frameon=False,fontsize=8,loc='upper right'); ax[1].set_title('(b) stability of the random tiling',fontsize=10)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_tr_phase.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_tr_phase.png',dpi=130,bbox_inches='tight')
print('mean Delta s',ds)
