"""Ising model on triangle + 30-degree-rhombus tilings (HCSS lambda* tilings).
Bonds: tile edges (length lambda, coupling J_lam) and rhombus short diagonals (core contacts, length 1, coupling J_1).
Ground-state energy from a weighted minimum T-join on the dual of the triangulation."""
import sys, math, cmath, collections
import numpy as np, pymatching
from scipy.spatial import cKDTree
LAM=2*math.cos(math.radians(15))
class TR:
    def __init__(self,P,M,tol=2e-3):
        self.P=np.asarray(P,float); self.M=np.asarray(M,float); N=len(self.P); self.N=N
        imgs=[];idx=[];sh=[]
        for i in (-1,0,1):
            for j in (-1,0,1):
                imgs.append(self.P+i*self.M[:,0]+j*self.M[:,1]); idx.append(np.arange(N)); sh.append(np.tile([i,j],(N,1)))
        X=np.vstack(imgs); idx=np.concatenate(idx); tree=cKDTree(X)
        nb=[[] for _ in range(N)]   # (j, dvec, type)
        self.chords=0
        for i in range(N):
            for k in tree.query_ball_point(self.P[i],LAM*(1+tol)):
                d=X[k]-self.P[i]; r=np.linalg.norm(d)
                if r<1e-9: continue
                if abs(r-1)<tol: nb[i].append((int(idx[k]),d,'1'))
                elif abs(r-LAM)<tol:
                    mid=self.P[i]+d/2
                    if len(tree.query_ball_point(mid,LAM/2*(1-1e-3)))==0: nb[i].append((int(idx[k]),d,'L'))
                    else: self.chords+=1
                elif r<1-tol: raise ValueError('overlap')
        self.chords//=2
        for i in range(N): nb[i].sort(key=lambda t: math.atan2(t[1][1],t[1][0]))
        self.nb=nb
        # bonds
        self.bid={}; self.btype=[]
        def key(i,j,d): 
            return (i,j,round(d[0],3),round(d[1],3)) if i<j or (i==j and (d[0],d[1])>(0,0)) else (j,i,round(-d[0],3)+0.0,round(-d[1],3)+0.0)
        self._key=key
        for i in range(N):
            for j,d,t in nb[i]:
                k=key(i,j,d)
                if k not in self.bid: self.bid[k]=len(self.btype); self.btype.append(t)
        # faces: half-edge (i, slot)
        pos={}
        for i in range(N):
            for s_,(j,d,t) in enumerate(nb[i]): pos[(i,j,round(d[0],3),round(d[1],3))]=s_
        seen=set(); self.faces=[]; self.fcent=[]; self.bond_faces=collections.defaultdict(list)
        for i in range(N):
            for s_ in range(len(nb[i])):
                if (i,s_) in seen: continue
                f=[]; a,sa=i,s_; p=self.P[i].copy(); pts=[]
                while (a,sa) not in seen:
                    seen.add((a,sa)); j,d,t=nb[a][sa]; f.append(self.bid[key(a,j,d)]); pts.append(p.copy()); p=p+d
                    sb=pos[(j,a,round(-d[0],3)+0.0,round(-d[1],3)+0.0)]
                    a,sa=j,(sb-1)%len(nb[j])
                self.faces.append(f); self.fcent.append(np.mean(pts,0))
        for fi,f in enumerate(self.faces):
            for b in f: self.bond_faces[b].append(fi)
        self.ftype=[]
        for f in self.faces:
            assert len(f)==3,('non-triangular face',len(f))
            n1=sum(1 for b in f if self.btype[b]=='1'); self.ftype.append('A' if n1==0 else 'B'); assert n1<=1
        self.NA=self.ftype.count('A'); self.NR=self.btype.count('1'); self.NL=self.btype.count('L')
        assert self.ftype.count('B')==2*self.NR and all(len(v)==2 for v in self.bond_faces.values())
    def ground(self,JL,J1):
        """H = JL sum_edges s s + J1 sum_diag s s (J>0 antiferro). Returns energy per vertex and frustrated bond counts."""
        wL,w1=abs(JL),abs(J1); sL=-1 if JL>0 else 1; s1=-1 if J1>0 else 1
        syn=np.zeros(len(self.faces),dtype=np.uint8)
        for fi,t in enumerate(self.ftype):
            sign=sL**3 if t=='A' else sL*sL*s1
            syn[fi]=1 if sign<0 else 0
        if syn.sum()==0: return -(wL*self.NL+w1*self.NR)/self.N,0,0
        m=pymatching.Matching(); eps=1e-9
        for b,(f1,f2) in self.bond_faces.items():
            m.add_edge(f1,f2,fault_ids={b},weight=max(wL if self.btype[b]=='L' else w1,eps))
        pred=m.decode(syn); fr=np.nonzero(pred)[0]
        nL=sum(1 for b in fr if self.btype[b]=='L'); n1=len(fr)-nL
        return (-(wL*self.NL+w1*self.NR)+2*(wL*nL+w1*n1))/self.N,nL,n1
    def summary(self):
        return dict(N=self.N,NA=self.NA,NR=self.NR,NL=self.NL,chords=self.chords,ratio=self.NA/max(self.NR,1))
def load(path='../data/tr_tilings.npz'):
    z=np.load(path); names=sorted({k[:-2] for k in z.files})
    return {n:TR(z[n+'_P'],z[n+'_M']) for n in names}
if __name__=='__main__':
    S=load()
    for n,t in S.items(): print(n,t.summary())
