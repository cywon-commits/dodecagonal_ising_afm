"""Signed four-term sum on the 2521-spin ideal approximant (path continuation) versus the largest-term estimate."""
import json, time, numpy as np
from kw import *
from kw_path import Path
N,B=bonds_of(ideal(3)); P=Path(N,B); Ks=[0.60,0.65,1.0,2.0,3.0]; t0=time.time()
r=P.lnZ(Ks,eps=0.003,step=0.02)
d=json.load(open('tstar.json')); Kg=np.array(d['K']); sep=np.array(d['sep']); sgt=np.array(d['sgt'])
out=[]
for x in r:
    i=int(round(x['K']/0.05))-1
    x.update(N=N,dpsi_sep_signed=sep[i]-x['signed']/N,dpsi_sep_max=sep[i]-x['maxterm']/N,dpsi_sig_signed=sgt[i]-x['signed']/N)
    out.append(x)
    print('K=%.2f signs %s resid %.1e  lnZ signed %.4f  largest %.4f  diff %.4f (%.1e per spin) | Delta psi tri+sq: signed %.5f largest %.5f'%(x['K'],x['signs'],x['resid'],x['signed'],x['maxterm'],x['signed']-x['maxterm'],(x['signed']-x['maxterm'])/N,x['dpsi_sep_signed'],x['dpsi_sep_max']))
print('LU factorisations',P.nlu,'time %.0f s'%(time.time()-t0))
json.dump(out,open('kw_path_ideal3.json','w'))
