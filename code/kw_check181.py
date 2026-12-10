"""Largest-term Kac-Ward estimate versus the signed four-term sum on the 181-spin ideal approximant."""
import json, numpy as np
from kw_signed import *
S=Signed(ideal(2)); d=json.load(open('tstar.json')); Ks=np.array(d['K']); sep=np.array(d['sep'])
print('N =',S.N)
for K in (0.60,0.65,1.0,2.0,3.0):
    r=S.lnZ(K); i=int(round(K/0.05))-1
    print('K=%.2f signs %s  lnZ: signed %.4f  largest term %.4f  difference %.4f (%.1e per spin)  | Delta psi (triangular+square): signed %.5f  largest %.5f'
          %(K,r['signs'],r['signed'],r['maxterm'],r['signed']-r['maxterm'],(r['signed']-r['maxterm'])/S.N,sep[i]-r['signed']/S.N,sep[i]-r['maxterm']/S.N))
