import sys, collections, random, math, time
import numpy as np, pymatching
from st import *
from tdep import ideal, majority, evaluate
class Skel:
    def __init__(self,T):
        self.T=T; self.keys=list(T.V); self.vid={k:i for i,k in enumerate(self.keys)}
        V=len(self.keys); self.V=V
        self.D=[T.dirs(T.V[k]) for k in self.keys]
        nb=lambda v,k: self.vid[T.key(T.V[self.keys[v]]+w[k%12])]
        self.nbr=[{k:nb(v,k) for k in self.D[v]} for v in range(V)]
        # nodes: hex(v,j): v*18+j ; ring(v,k): v*18+6+k ; then outside
        self.nout=0; self.out={}   # (v,k) -> node id (outside tile) for non-bond k
        base=18*V; tri_id={}; sq_id={}
        self.fixed_edges=[]; self.fixed_tri=[]
        for v in range(V):
            d=self.D[v]
            for i in range(len(d)):
                a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
                if gp==2:
                    key=tuple(sorted((v,self.nbr[v][a],self.nbr[v][b])))
                    if key not in tri_id: tri_id[key]=base+self.nout; self.nout+=1; self.fixed_tri.append(tri_id[key])
                    self.out[(v,(a+1)%12)]=tri_id[key]
                else:
                    u1=self.nbr[v][a]; u2=self.nbr[v][b]; u3=self.nbr[u1][b]
                    key=tuple(sorted((v,u1,u2,u3)))
                    if key not in sq_id:
                        inner=base+self.nout; self.nout+=1; stars={}
                        sq_id[key]=(inner,stars)
                    inner,stars=sq_id[key]
                    for side_other,k in ((u1,(a+1)%12),(u2,(a+2)%12)):
                        sk=frozenset((v,side_other))
                        if sk not in stars:
                            stars[sk]=base+self.nout; self.nout+=1; self.fixed_tri.append(stars[sk]); self.fixed_edges.append((stars[sk],inner))
                        self.out[(v,k)]=stars[sk]
        self.N=base+self.nout; self.ntri=len(tri_id); self.nsq=len(sq_id)
    def graph(self,tau):
        E=list(self.fixed_edges); syn=np.zeros(self.N,dtype=np.uint8)
        syn[self.fixed_tri]=1
        for v in range(self.V):
            t=tau[v]; b=v*18
            for j in range(6): E.append((b+j,b+(j+1)%6)); syn[b+j]=1
            for k in range(12):
                E.append((b+6+k,b+6+(k+1)%12))
                if k%2==t: syn[b+6+k]=1
                else: E.append((b+6+k,b+((k-t-1)//2)%6))
                if k in self.nbr[v]:
                    u=self.nbr[v][k]
                    if v<u or (v==u): E.append((b+6+k,u*18+6+(k+6)%12))
                else: E.append((b+6+k,self.out[(v,k)]))
        return E,syn
    def X(self,tau):
        E,syn=self.graph(tau)
        m=pymatching.Matching()
        for ei,(a,b) in enumerate(E): m.add_edge(a,b,fault_ids={ei},weight=1)
        return int(m.decode(syn).sum())-int(syn.sum())//2
if __name__=='__main__':
    n=int(sys.argv[1]); T=ideal(n); S=Skel(T); random.seed(2)
    tmd=majority(T); tm=[tmd[k] for k in S.keys]
    t0=time.time(); print('fast majority',S.X(tm),'time',time.time()-t0,'V',S.V,'T',S.ntri,'S',S.nsq)
    print('uniform',S.X([0]*S.V),S.X([1]*S.V),'minority',S.X([1-t for t in tm]))
    if n<=2:
        for i in range(3):
            tau=[random.randint(0,1) for _ in range(S.V)]
            print('check',S.X(tau),evaluate(T,{k:tau[i] for i,k in enumerate(S.keys)}))
    xs=[S.X([random.randint(0,1) for _ in range(S.V)]) for _ in range(40)]
    print('random mean',np.mean(xs),'sd',np.std(xs),'min',min(xs),'max',max(xs),' 2V=',2*S.V)
