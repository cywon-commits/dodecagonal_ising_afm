"""Signed four-term Kac-Ward sum for large tori by continuation of the square roots along a path in the complex K plane.
P_s(K) = det^{1/2}(1 - Lambda_s(K)) is real-analytic in K with P_s(0)=1. Following arg det continuously along
K(tau) = tau*K_max + i*eps (and dropping back to the real axis at the requested K) gives the sign of P_s there:
each simple real zero passed contributes a phase pi, complex-conjugate pairs contribute nothing.
Works for one coupling (square-triangle tilings) and for two couplings K_L, K_1 = r*K_L (triangle-rhombus tilings)."""
import sys, math, cmath, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
def parity(p):
    p=list(p); seen=[False]*len(p); s=1
    for i in range(len(p)):
        if not seen[i]:
            j=i; L=0
            while not seen[j]: seen[j]=True; j=p[j]; L+=1
            if L%2==0: s=-s
    return s
class Path:
    def __init__(self,N,bonds,ratio=None):
        """bonds: (i,j,angle,w1,w2[,type]); type 'L' or '1' with couplings K and ratio*K (antiferromagnetic K>0)."""
        self.N=N; de=[]
        for b in bonds:
            i,j,a,x,y=b[:5]; ty=b[5] if len(b)>5 else 'L'
            de.append((i,j,a,x,y,ty)); de.append((j,i,a+math.pi,-x,-y,ty))
        out_of=[[] for _ in range(N)]
        for e,d in enumerate(de): out_of[d[0]].append(e)
        rows=[];cols=[];ph=[];w1=[];w2=[];isL=[]
        for e,(i,j,a,x,y,ty) in enumerate(de):
            for e2 in out_of[j]:
                if e2==(e^1): continue
                da=(de[e2][2]-a+math.pi)%(2*math.pi)-math.pi
                rows.append(e); cols.append(e2); ph.append(cmath.exp(0.5j*da)); w1.append(de[e2][3]%2); w2.append(de[e2][4]%2); isL.append(de[e2][5]=='L')
        self.n=len(de); self.rows=np.array(rows); self.cols=np.array(cols); self.ph=np.array(ph); self.w1=np.array(w1); self.w2=np.array(w2); self.isL=np.array(isL)
        self.nL=sum(1 for b in bonds if (b[5] if len(b)>5 else 'L')=='L'); self.n1=len(bonds)-self.nL; self.ratio=ratio; self.nlu=0
    def logdet(self,K,s):
        """complex log det (modulus exact, phase mod 2 pi) of 1 - Lambda_s at complex K"""
        vL=-cmath.tanh(K); v1=-cmath.tanh(self.ratio*K) if self.ratio is not None else 0
        d=np.where(self.isL,vL,v1)*self.ph*(1-2*((s[0]*self.w1+s[1]*self.w2)%2))
        M=sp.identity(self.n,dtype=complex,format='csc')-sp.csc_matrix((d,(self.rows,self.cols)),shape=(self.n,self.n))
        lu=sl.splu(M); u=lu.U.diagonal(); self.nlu+=1
        sg=parity(lu.perm_r)*parity(lu.perm_c)
        return float(np.sum(np.log(np.abs(u)))), float((np.sum(np.angle(u))+(0 if sg>0 else math.pi))%(2*math.pi))
    def track(self,Ks,eps=0.02,step=0.02,maxd=0.8):
        """returns for each sector the list of (sign, ln|P_s|, residual) at the real couplings Ks (increasing)."""
        res=[]
        for s in ((0,0),(1,0),(0,1),(1,1)):
            out=[]
            def advance(Ka,tha,Kb):
                # continuous phase from Ka to Kb; the step length is chosen from a local estimate of the phase rate
                # (probe at distance 1e-5), so that a large change cannot be aliased by multiples of 2 pi
                th=tha; cur=Ka; lm,pc=self.logdet(cur,s); tot=abs(Kb-Ka); u=(Kb-Ka)/tot if tot>0 else 0
                while abs(Kb-cur)>1e-14:
                    rem=abs(Kb-cur); dl=min(1e-5,rem)
                    _,pp=self.logdet(cur+u*dl,s); rate=((pp-pc+math.pi)%(2*math.pi)-math.pi)/dl
                    h=min(rem,0.4/max(abs(rate),1e-9))
                    while True:
                        lm,pn=self.logdet(cur+u*h,s); d=(pn-pc+math.pi)%(2*math.pi)-math.pi
                        if abs(d-rate*h)<0.4 or h<2e-5: break
                        h*=0.5
                    th+=d; cur=cur+u*h; pc=pn
                return th,lm
            K=0j; th=0.0
            th,_=advance(K,th,1j*eps); K=1j*eps
            for Kt in Ks:
                while K.real<Kt-1e-12:
                    Kn=complex(min(K.real+step,Kt),eps); th,_=advance(K,th,Kn); K=Kn
                thd,lm=advance(K,th,complex(Kt,0.0))
                out.append((1 if math.cos(thd/2)>0 else -1,0.5*lm,abs(math.sin(thd/2))))
            res.append(out)
        return res
    def lnZ(self,Ks,**kw):
        tr=self.track(Ks,**kw); out=[]
        for j,K in enumerate(Ks):
            p=[tr[s][j] for s in range(4)]; m=max(x[1] for x in p)
            c=0.5*(-p[0][0]*math.exp(p[0][1]-m)+sum(x[0]*math.exp(x[1]-m) for x in p[1:]))
            pref=self.N*math.log(2)+self.nL*math.log(math.cosh(K))+(self.n1*math.log(math.cosh(self.ratio*K)) if self.ratio is not None else 0)
            out.append(dict(K=K,signed=pref+m+math.log(c) if c>0 else float('nan'),maxterm=pref+m,signs=[x[0] for x in p],resid=max(x[2] for x in p)))
        return out
if __name__=='__main__':
    from kw import *
    from kw_signed import Signed
    for name,T in (('square 4x4',square(4)),('sigma L=2',sigma(2)),('ideal n=1',ideal(1)),('ideal n=2',ideal(2))):
        N,B=bonds_of(T); P=Path(N,B); S=Signed(T); Ks=[0.3,0.65,1.2,2.0,2.5]; t0=time.time()
        r=P.lnZ(Ks)
        for x in r:
            e=S.lnZ(x['K'])
            print('%-11s K=%.2f path: signed %.4f signs %s (resid %.1e) | eigenvalues: signed %.4f signs %s'%(name,x['K'],x['signed'],x['signs'],x['resid'],e['signed'],e['signs']))
        print('   LU factorisations',P.nlu,'time %.0f s'%(time.time()-t0),flush=True)
