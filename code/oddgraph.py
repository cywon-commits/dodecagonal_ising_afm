"""Odd-cluster matching formula  X = c4 + c1 + c3 - M*  versus exact minimum T-join."""
import sys, collections, random, json
import numpy as np, networkx as nx, pymatching
from st import *
from cert import build
from tdep import inflate_tau, majority, ideal
def analyse(T,tau,exact=True):
    N=inflate_tau(T,tau); faces,ef=build(N)
    fl=list(faces); fid={f:i for i,f in enumerate(fl)}; typ=[faces[f] for f in fl]
    edges=[(fid[l[0]],fid[l[1]]) for l in ef.values()]
    adj=[[] for _ in fl]; par=list(range(len(fl)))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in edges:
        adj[a].append(b); adj[b].append(a)
        if typ[a]==3 and typ[b]==3: par[f(a)]=f(b)
    cl=collections.defaultdict(list)
    for i,t in enumerate(typ):
        if t==3: cl[f(i)].append(i)
    cnt=collections.Counter(len(m) for m in cl.values())
    # odd clusters and their "ports" (triangles that may be linked outward)
    port={}   # triangle -> cluster id
    for r,m in cl.items():
        if len(m)==1: port[m[0]]=r
        elif len(m)==3:
            for t in m:
                if sum(1 for b in adj[t] if typ[b]==3)==1: port[t]=r
    G=nx.Graph(); G.add_nodes_from(r for r,m in cl.items() if len(m) in (1,3))
    kinds=collections.Counter()
    for i,t in enumerate(typ):
        if t!=4: continue
        ps=[b for b in adj[i] if b in port]
        for x in range(len(ps)):
            for y in range(x+1,len(ps)):
                if port[ps[x]]!=port[ps[y]]: G.add_edge(port[ps[x]],port[ps[y]])
    M=nx.max_weight_matching(G,maxcardinality=True)
    for a,b in M: kinds[tuple(sorted((len(cl[a]),len(cl[b]))))]+=1
    Xf=cnt[4]+cnt[1]+cnt[3]-len(M)
    res=dict(c1=cnt[1],c3=cnt[3],c4=cnt[4],M=len(M),Xformula=Xf,kinds=dict(kinds))
    if exact:
        m=pymatching.Matching()
        for ei,(a,b) in enumerate(edges): m.add_edge(a,b,fault_ids={ei},weight=1)
        syn=np.array([1 if t==3 else 0 for t in typ],dtype=np.uint8)
        res['X']=int(m.decode(syn).sum())-int(syn.sum())//2
    return res
if __name__=='__main__':
    T=ideal(2); keys=list(T.V); random.seed(4)
    tmd=majority(T)
    tests=[('majority',tmd),('minority',{k:1-v for k,v in tmd.items()}),('uniform0',{k:0 for k in keys}),('uniform1',{k:1 for k in keys})]
    for i in range(8): tests.append(('random',{k:random.randint(0,1) for k in keys}))
    try:
        b=json.load(open('anneal_cont_12.json'))['tau']; tests.append(('annealed',{k:b[i] for i,k in enumerate(keys)}))
    except Exception as e: print(e)
    for name,tau in tests:
        r=analyse(T,tau); print(name,r['X'],r['Xformula'],'diff',r['X']-r['Xformula'],{k:r[k] for k in ('c1','c3','c4','M')},r['kinds'])
