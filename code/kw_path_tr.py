"""Triangle-rhombus tilings, antiferromagnetic couplings: signed four-term sum (path continuation) versus the
largest-term estimate at the stability boundary K*(r) of tr_phase.json."""
import json, sys, time, math, numpy as np
from tr import *
from tr_kw import bonds, tri_exact, rhomb_exact
from kw_path import Path
S0=math.log(4421)/19
S=load(); ph={round(x['r'],1):x for x in json.load(open('tr_phase.json'))}
ref=S['approx']; xA=(ref.NA/2)/ref.N; xB=ref.NR/ref.N
jobs=[(0.0,'rt0'),(0.5,'rt0'),(0.5,'rt1'),(0.0,'rt1'),(0.8,'rt0')]
out=[]
for r,name in jobs:
    t=S[name]; P=Path(t.N,bonds(t),ratio=r); Ks=round(1/ph[r]['Tstar'],3); t0=time.time()
    x=P.lnZ([Ks],eps=0.005,step=0.02)[0]
    dem=xA*tri_exact(Ks,n=900)+xB*rhomb_exact(Ks,r*Ks,n=900)
    x.update(r=r,sample=name,N=t.N,dpsi_signed=dem-x['signed']/t.N,dpsi_max=dem-x['maxterm']/t.N,nlu=P.nlu,dE=ph[r]['dE'])
    out.append(x); json.dump(out,open('kw_path_tr.json','w'))
    print('r=%.1f %s K*=%.3f signs %s resid %.1e  lnZ signed %.4f largest %.4f diff %.4f (%.1e per particle) | Delta psi signed %.5f largest %.5f (target %.4f) | shift of K* ~ %.4f | %d LU, %.0f s'
          %(r,name,Ks,x['signs'],x['resid'],x['signed'],x['maxterm'],x['signed']-x['maxterm'],(x['signed']-x['maxterm'])/t.N,x['dpsi_signed'],x['dpsi_max'],S0,(x['dpsi_max']-x['dpsi_signed'])/max(ph[r]['dE'],1e-9),P.nlu,time.time()-t0),flush=True)
