"""Stability boundary T*(r) of the triangle-rhombus random tiling, all-antiferromagnetic couplings (r=J_1/J_lam<1)."""
import json, math, numpy as np
from tr import *
from tr_kw import bonds, lnz, tri_exact, rhomb_exact
S0=math.log(4421)/19
S=load(); names=['rt0','rt1']; BD={n:bonds(S[n]) for n in names}; ref=S['approx']; xA=(ref.NA/2)/ref.N; xB=ref.NR/ref.N
dEr={x['r']:x['dE'] for x in json.load(open('tr_r.json'))}
def dpsi(K,r):
    dem=xA*tri_exact(K,n=900)+xB*rhomb_exact(K,r*K,n=900)
    v=[lnz(S[n].N,BD[n],K,r*K) for n in names]
    return dem-np.mean([x[0] for x in v]), max(x[1] for x in v)
out=[]
for r in (0.0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8):
    lo,hi=0.5,9.0
    for it in range(12):
        mid=0.5*(lo+hi); d,sp=dpsi(mid,r)
        if d>S0: hi=mid
        else: lo=mid
    Ks=0.5*(lo+hi); d6,sp6=dpsi(6.0,r); ds=6.0*dEr[round(r,2)]-d6     # s_spin(RT)-s_spin(demixed) at low T
    est=dEr[round(r,2)]/(S0+ds)
    out.append(dict(r=r,Tstar=1/Ks,dE=dEr[round(r,2)],ds=ds,Tstar_lowT=est,spread=sp6))
    print('r %.1f  T* %.3f   dE %.4f  Delta s_spin %.4f  low-T formula %.3f  (spread %.4f)'%(r,1/Ks,dEr[round(r,2)],ds,est,sp6),flush=True)
json.dump(out,open('tr_phase.json','w'))
