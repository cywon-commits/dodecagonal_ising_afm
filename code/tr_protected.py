"""Protected regime (antiferromagnetic J_1 > J_lam): ground states = perfect matchings of the faces through tile edges.
Residual entropy (Kasteleyn), frozen bonds, rigid chains and the effective model of chains."""
import sys, math, collections, json
import numpy as np
from tr import *
from tr_core import core_components
import ent, ent2
class Box:
    def __init__(self,M):
        self.P1=complex(M[0,0],M[1,0]); self.P2=complex(M[0,1],M[1,1]); self.det=self.P1.real*self.P2.imag-self.P1.imag*self.P2.real
    def frac(self,z):
        return ((z.real*self.P2.imag-z.imag*self.P2.real)/self.det,(self.P1.real*z.imag-self.P1.imag*z.real)/self.det)
def analyse(t,frozen=True):
    bx=Box(t.M)
    def mi(dz):
        x,y=bx.frac(dz); return dz-round(x)*bx.P1-round(y)*bx.P2
    vpos=[complex(c[0],c[1]) for c in t.fcent]
    ge=[(f[0],f[1],(b,)) for b,f in t.bond_faces.items() if t.btype[b]=='L']
    comp,ce=ent2.components(len(vpos),ge)
    lng=0.0; prob={}
    for r_,vs in comp.items():
        loc={v:i for i,v in enumerate(vs)}; g=[(loc[a],loc[b],u) for a,b,u in ce[r_]]; vp=[vpos[v] for v in vs]
        if len(vs)%2: return None
        orient,wrap,info=ent.kasteleyn(bx,mi,vp,g)
        if info['bad']: return None
        if info['euler']==2: lps=[ent.pfaffs(vp,g,orient,[(0,0)]*len(g))[0]]; best=0
        else: lps=ent.pfaffs(vp,g,orient,wrap); best=int(np.argmax(lps))
        if not np.isfinite(max(lps)): return None
        lng+=max(lps)
        if frozen:
            n=len(vs); K=np.zeros((n,n)); ws=[(0,0),(1,0),(0,1),(1,1)][best] if info['euler']!=2 else (0,0)
            sg=[orient[i]*((-1)**((ws[0]*wrap[i][0]+ws[1]*wrap[i][1])%2)) for i in range(len(g))]
            for i,(a,b,u) in enumerate(g): K[a,b]+=sg[i]; K[b,a]-=sg[i]
            Ki=np.linalg.inv(K)
            for i,(a,b,u) in enumerate(g): prob[u[0]]=abs(sg[i]*Ki[b,a])
    out=dict(lng=lng,s=lng/t.N,ncomp=len(comp))
    if frozen:
        p=np.array(list(prob.values())); out['frac_never']=float(np.mean(p<1e-6)); out['frac_always']=float(np.mean(p>1-1e-6)); out['mean_p']=float(p.mean())
        # rigid clusters: union particles joined by diagonals or by frozen edges
        par=list(range(t.N))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for (i,j,dx,dy),b in t.bid.items():
            if t.btype[b]=='1' or prob.get(b,0.5)<1e-6 or prob.get(b,0.5)>1-1e-6: par[f(i)]=f(j)
        sz=collections.Counter(f(i) for i in range(t.N)); out['rigid_largest']=max(sz.values())/t.N; out['rigid_clusters']=len(sz)
        out['prob']=prob
    return out
def effective(t):
    comp,col,sizes,odd,deg=core_components(t)
    m=collections.Counter(); internal=0
    for (i,j,dx,dy),b in t.bid.items():
        if t.btype[b]!='L': continue
        e=(1 if col[i]==col[j] else -1)
        if comp[i]==comp[j]: internal+=1
        else: m[(min(comp[i],comp[j]),max(comp[i],comp[j]))]+=e
    return len(sizes),internal,collections.Counter(m.values())
if __name__=='__main__':
    S=load()
    for n in ('approx','rt1','rt2','rt3','rt6','rt7','rt0'):
        t=S[n]; r=analyse(t); nch,internal,mh=effective(t)
        print(n,'chains',nch,'internal lambda-edges',internal,'effective couplings m:',dict(sorted(mh.items())))
        if r is None: print('   no perfect matching without diagonals'); continue
        print('   ln g %.3f  s0 per particle %.4f  per chain %.4f | edges never frustrated %.3f, always %.3f | rigid clusters %d, largest %.3f'%(r['lng'],r['s'],r['lng']/nch,r['frac_never'],r['frac_always'],r['rigid_clusters'],r['rigid_largest']),flush=True)
