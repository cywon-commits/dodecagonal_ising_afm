"""Ferromagnetic coupling: same comparison (no frustration)."""
import json, math, numpy as np
from kw import *
Ks=[0.05*i for i in range(1,31)]
def tri_f(K,n=800):
    a=(np.arange(n)+0.5)*2*np.pi/n; A,B=np.meshgrid(a,a); c=math.cosh(2*K); s=math.sinh(2*K)
    return math.log(2)+0.5*np.mean(np.log(c**3+s**3-s*(np.cos(A)+np.cos(B)+np.cos(A+B))))
def sq_f(K,n=800):
    a=(np.arange(n)+0.5)*2*np.pi/n; A,B=np.meshgrid(a,a)
    return math.log(2)+0.5*np.mean(np.log(math.cosh(2*K)**2-math.sinh(2*K)*(np.cos(A)+np.cos(B))))
T=ideal(3); N,B=bonds_of(T); s3=math.sqrt(3); xt=1/(1+s3/2); xs=1-xt
out=[]
for K in Ks:
    res,pref=lnZ_parts(N,B,K,afm=False); q=(pref+max(res))/N; sp=(max(res)-min(res))/N
    d=xt*tri_f(K)+xs*sq_f(K)-q; out.append((K,q,d,sp))
    print('K %.2f T %.2f psi_QC %.5f sep-QC %.5f spread %.5f'%(K,1/K,q,d,sp),flush=True)
json.dump(out,open('ferro.json','w'))
print('max sep-QC',max(o[2] for o in out))
