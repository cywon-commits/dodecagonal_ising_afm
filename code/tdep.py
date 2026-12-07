import sys, collections, random, time
import numpy as np, pymatching
from st import *
from cert import build
def inflate_tau(T,tau):
    N=Til(T.P1*s,T.P2*s,[])
    for k0,z in T.V.items():
        p=tau[k0]; c=z*s; N.add(c)
        for k in range(12):
            N.add(c+w[k]+w[(k+1)%12])
            if k%2==p: N.add(c+w[k])
    return N
def majority(T):
    tau={}
    for k0,z in T.V.items():
        d=T.dirs(z); ev=sum(1 for k in d if k%2==0); tau[k0]=0 if ev>len(d)-ev else 1
    return tau
def ideal(n):
    T=Til(1+0j,w[2],[0j])
    for it in range(n): T=inflate(T,'majority')
    return T
def evaluate(T,tau,detail=False):
    N=inflate_tau(T,tau); faces,ef=build(N)
    fl=list(faces); fid={f:i for i,f in enumerate(fl)}; typ=[faces[f] for f in fl]
    edges=[(fid[l[0]],fid[l[1]]) for l in ef.values()]
    m=pymatching.Matching()
    for ei,(a,b) in enumerate(edges): m.add_edge(a,b,fault_ids={ei},weight=1)
    syn=np.array([1 if t==3 else 0 for t in typ],dtype=np.uint8)
    Nf=int(m.decode(syn).sum()); Nt=int(syn.sum())
    X=Nf-Nt//2
    if not detail: return X
    par=list(range(len(fl)))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    adj=[[] for _ in fl]
    for a,b in edges:
        adj[a].append(b); adj[b].append(a)
        if typ[a]==3 and typ[b]==3: par[f(a)]=f(b)
    cl=collections.defaultdict(list)
    for i,t in enumerate(typ):
        if t==3: cl[f(i)].append(i)
    feat=collections.Counter()
    single=set()
    for r,mm in cl.items():
        k=len(mm)
        if k==1: single.add(mm[0])
        if k==3:
            # path of 3: gap-centred (m=2) or star-centred: distinguish by middle's square neighbour
            mid=[t for t in mm if sum(1 for b in adj[t] if typ[b]==3)==2][0]
            k='3s' if any(typ[b]==4 for b in adj[mid]) else '3g'
        if k==4:
            k='4star' if any(sum(1 for b in adj[t] if typ[b]==3)==3 for t in mm) else '4path'
        feat['c%s'%k]+=1
    for i,t in enumerate(typ):
        if t==4:
            ns=sum(1 for b in adj[i] if b in single)
            if ns>=2: feat['sq%dsingles'%ns]+=1
    return X,Nt,len(N.V),feat
if __name__=='__main__':
    n=int(sys.argv[1]); T=ideal(n); V=len(T.V); random.seed(1)
    tm=majority(T)
    t0=time.time(); r=evaluate(T,tm,True); print('majority',r,'time',time.time()-t0,'V parent',V)
    print('minority',evaluate(T,{k:1-v for k,v in tm.items()},True))
    print('uniform',evaluate(T,{k:0 for k in tm},True))
    rows=[]
    for i in range(12):
        tau={k:random.randint(0,1) for k in tm}; r=evaluate(T,tau,True); rows.append(r); print('random',r[0],dict(r[3]))
