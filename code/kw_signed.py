"""Signed combination of the four Kac-Ward terms on the torus.
Z = 2^N cosh(K)^Nb * (1/2)(-P00 + P10 + P01 + P11), with P_s(v) = sqrt(det(I - v Lambda_s)) continued from P_s(0)=1.
P_s is a polynomial in v, so its sign at a given v is (-1)^(number of its real roots between 0 and v); the roots are
1/lambda for the real eigenvalues lambda of Lambda_s, each counted with half its multiplicity in the determinant.
Dense eigenvalues: practical up to a few thousand directed edges (181-spin approximant: 918)."""
import sys, math, cmath
import numpy as np
from kw import *
def lam_matrices(N,B):
    de=[]
    for i,j,a,x,y in B:
        de.append((i,j,a,x,y)); de.append((j,i,a+math.pi,-x,-y))
    out_of=[[] for _ in range(N)]
    for e,d in enumerate(de): out_of[d[0]].append(e)
    n=len(de); mats=[]
    for s1,s2 in ((0,0),(1,0),(0,1),(1,1)):
        M=np.zeros((n,n),dtype=complex)
        for e,(i,j,a,x,y) in enumerate(de):
            for e2 in out_of[j]:
                if e2==(e^1): continue
                da=(de[e2][2]-a+math.pi)%(2*math.pi)-math.pi
                M[e,e2]=(-1)**((s1*de[e2][3]+s2*de[e2][4])%2)*cmath.exp(0.5j*da)
        mats.append(M)
    return mats
class Signed:
    def __init__(self,T,tol=1e-5):
        self.N,self.B=bonds_of(T); self.nb=len(self.B); self.tol=tol
        self.ev=[np.linalg.eigvals(M) for M in lam_matrices(self.N,self.B)]
    def parts(self,K,afm=True):
        v=-math.tanh(K) if afm else math.tanh(K); out=[]
        for ev in self.ev:
            lnabs=0.5*float(np.sum(np.log(np.abs(1-v*ev))))
            real=ev[np.abs(ev.imag)<self.tol*np.maximum(1,np.abs(ev))].real
            # real roots 1/lambda of the determinant lying strictly between 0 and v
            cnt=int(np.sum((real*v>1+1e-9)))
            assert cnt%2==0,('odd number of real roots',cnt)
            out.append(((-1)**(cnt//2),lnabs))
        return out
    def lnZ(self,K,afm=True):
        p=self.parts(K,afm); m=max(x[1] for x in p)
        c=0.5*(-p[0][0]*math.exp(p[0][1]-m)+sum(s*math.exp(l-m) for s,l in p[1:]))
        pref=self.N*math.log(2)+self.nb*math.log(math.cosh(K))
        return dict(signed=pref+m+math.log(c) if c>0 else float('nan'),maxterm=pref+m,signs=[x[0] for x in p],lnP=[pref+x[1] for x in p],comb=c)
if __name__=='__main__':
    print('validation against brute-force enumeration')
    for name,T in (('square 4x4',square(4)),('triangular 4x4',triangular(4)),('sigma L=2',sigma(2)),('3^3.4^2 L=3',hphase(3)),('ideal n=1',ideal(1))):
        S=Signed(T)
        for K in (0.3,0.65,1.2,2.5):
            r=S.lnZ(K); ex=brute(S.N,S.B,K)
            print('%-15s N=%2d K=%.2f  enumeration %.4f  signed sum %.4f  max term %.4f  signs %s'%(name,S.N,K,ex,r['signed'],r['maxterm'],r['signs']))
