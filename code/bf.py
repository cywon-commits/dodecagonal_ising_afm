import sys, itertools, collections
from ent import *
n=int(sys.argv[1])
T,fl,typ,edges,ekeys,adj,pos,mi,vpos,gedges,ns,nc=gprime(n)
keys=list(T.V); kid={k:i for i,k in enumerate(keys)}
bonds=[(kid[a],kid[b]) for a,b in ekeys]
N=len(keys)
if N<=20:
    import numpy as np
    s=((np.arange(2**N)[:,None]>>np.arange(N))&1)*2-1
    nf=np.zeros(2**N,dtype=int)
    for a,b in bonds: nf+= (s[:,a]==s[:,b])
    print('brute spins: min Nf',nf.min(),'degeneracy',(nf==nf.min()).sum(), 'Nt/2+..',)
# exact PM count of G' with homology classification
nv=len(vpos); nbr=collections.defaultdict(list)
for gi,(a,b,u) in enumerate(gedges): nbr[a].append((b,gi)); nbr[b].append((a,gi))
# two noncontractible vertex cycles in original lattice: walk direction 0 and direction 2
def cyc(k):
    z=T.V[keys[0]]; start=T.key(z); path=[]; cur=z
    while True:
        nx=cur+w[k]
        if T.key(nx) not in T.V: return None
        path.append(tuple(sorted([T.key(cur),T.key(nx)]))); cur=nx
        if T.key(cur)==start: return path
cycs=[]
for k in range(12):
    for v in keys:
        z=T.V[v]; cur=z; path=[]; okc=True
        for _ in range(400):
            nx=cur+w[k]
            if T.key(nx) not in T.V: okc=False;break
            path.append(tuple(sorted([T.key(cur),T.key(nx)]))); cur=nx
            if T.key(cur)==v: break
        else: okc=False
        if okc:
            x,y=T.frac(cur-z); cycs.append(((round(x)%2,round(y)%2),path)); break
print('cycles found classes',[c[0] for c in cycs])
eid={e:i for i,e in enumerate(ekeys)}
sys.setrecursionlimit(100000)
cnt=collections.Counter()
used=[False]*nv; J=collections.Counter()
order=sorted(range(nv),key=lambda v:(vpos[v].real,vpos[v].imag))
def rec(i):
    while i<nv and used[order[i]]: i+=1
    if i==nv:
        Js={e for e,c in J.items() if c%2}
        sig=tuple((sum(1 for e in p if eid[e] in Js)+len(p))%2 for cl_,p in cycs)
        cnt[(len(Js),sig)]+=1; return
    v=order[i]; used[v]=True
    for b,gi in nbr[v]:
        if not used[b]:
            used[b]=True
            for e in gedges[gi][2]: J[e]+=1
            rec(i+1)
            for e in gedges[gi][2]: J[e]-=1
            used[b]=False
    used[v]=False
rec(0)
print('PM count by (Nf, cycle parities):',dict(cnt),'total',sum(cnt.values()))
