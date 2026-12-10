"""Checks of the path-continuation signs on triangle-rhombus graphs.
(1) 'rows' crystal (600 particles): eigenvalue method (valid for r=0 and r=1, where P_s is a polynomial in one variable).
(2) sample rt0, r=0: locate on the real K axis the zero of P_11 that the path method reports below K*=1.543."""
import math, cmath, numpy as np
from tr import *
from tr_kw import bonds
from kw_path import Path
S=load()
def eig_signed(t,r,K):
    B=[b for b in bonds(t) if (b[5]=='L' or r==1)]
    de=[]
    for i,j,a,x,y,ty in B: de.append((i,j,a,x,y)); de.append((j,i,a+math.pi,-x,-y))
    out_of=[[] for _ in range(t.N)]
    for e,d in enumerate(de): out_of[d[0]].append(e)
    v=-math.tanh(K); parts=[]
    for s1,s2 in ((0,0),(1,0),(0,1),(1,1)):
        M=np.zeros((len(de),len(de)),dtype=complex)
        for e,(i,j,a,x,y) in enumerate(de):
            for e2 in out_of[j]:
                if e2==(e^1): continue
                da=(de[e2][2]-a+math.pi)%(2*math.pi)-math.pi
                M[e,e2]=(-1)**((s1*de[e2][3]+s2*de[e2][4])%2)*cmath.exp(0.5j*da)
        ev=np.linalg.eigvals(M); real=ev[np.abs(ev.imag)<1e-5*np.maximum(1,np.abs(ev))].real
        cnt=int(np.sum(real*v>1+1e-9)); parts.append(((-1)**(cnt//2) if cnt%2==0 else 0,0.5*float(np.sum(np.log(np.abs(1-v*ev))))))
    return [p[0] for p in parts]
t=S['rows']
for r in (0.0,1.0):
    P=Path(t.N,bonds(t),ratio=r); Ks=[0.6,1.2,2.0]
    pr=P.lnZ(Ks,eps=0.01)
    for x in pr: print('rows r=%.0f K=%.1f  path signs %s   eigenvalue signs %s'%(r,x['K'],x['signs'],eig_signed(t,r,x['K'])),flush=True)
t=S['rt0']; P=Path(t.N,bonds(t),ratio=0.0)
def f(K,s): return 0.5*P.logdet(complex(K,0),s)[0]
Kg=np.arange(0.05,1.5431,0.01); g=np.array([f(K,(1,1))-f(K,(1,0)) for K in Kg]); i=int(np.argmin(g))
a,b=Kg[max(i-1,0)],Kg[min(i+1,len(Kg)-1)]; h=lambda K: f(K,(1,1))-f(K,(1,0))
for it in range(40):
    m1=a+(b-a)*0.382; m2=a+(b-a)*0.618
    if h(m1)<h(m2): b=m2
    else: a=m1
K0=0.5*(a+b)
print('rt0 r=0: min of ln|P11/P10| on the grid %.2f at K=%.2f; refined zero of P11 at K=%.6f with ln|P11| - ln|P10| = %.1f'%(g[i],Kg[i],K0,f(K0,(1,1))-f(K0,(1,0))))
