import sys, collections
from lab import *
def analyze(N):
    L=levels(N); cur=L[N]; F=cur['F']; T=F['T']; cls=cur['cls']
    P={}
    for k0,z in T.V.items():
        d=T.dirs(z); ev=sum(1 for k in d if k%2==0); P[k0]=0 if ev>len(d)-ev else 1
    def epar(a,b):  # parity of edge direction
        dz=F['mi'](T.V[b]-T.V[a]); k=round(cmath.phase(dz)/(math.pi/6))%12; return k%2
    def etype(a,b):
        q=epar(a,b); return (P[a]==q,P[b]==q)   # maj flags at a,b
    ekey2i={e:i for i,e in enumerate(F['ekeys'])}
    # Mm edges
    node={}  # edge index -> info
    sq_nodes=collections.defaultdict(list); tri_nodes=collections.defaultdict(list)
    forced={}
    for fi,f in enumerate(F['fl']):
        if len(f)!=4: continue
        # order cyclic
        z0=T.V[f[0]]; pts=[(cmath.phase(F['mi'](T.V[k]-z0)+z0-F['pos'][fi]),k) for k in f]; pts.sort(); cyc=[k for _,k in pts]
        sides=[(cyc[i],cyc[(i+1)%4]) for i in range(4)]
        ty=[etype(a,b) for a,b in sides]
        mm=[i for i in range(4) if ty[i]==(False,False)]; MM=[i for i in range(4) if ty[i]==(True,True)]
        assert len(mm)==1 and len(MM)==1
        mmset=set(sides[mm[0]])
        for i in range(4):
            if ty[i][0]!=ty[i][1]:
                a,b=sides[i]; maj=a if ty[i][0] else b
                ei=ekey2i[tuple(sorted(sides[i]))]
                sq_nodes[fi].append(ei)
                forced.setdefault(fi,{})[ei]=(maj in mmset)   # end-capable
    for fi,f in enumerate(F['fl']):
        if len(f)!=3: continue
        es=[(f[0],f[1]),(f[0],f[2]),(f[1],f[2])]
        for a,b in es:
            t=etype(a,b)
            if t[0]!=t[1]: tri_nodes[fi].append(ekey2i[tuple(sorted((a,b)))])
    assert all(len(v)==2 for v in sq_nodes.values()) and all(len(v)==2 for v in tri_nodes.values())
    # beta triangles: class gap with m=0 -> all edges MM and cluster size 4 center
    beta=[fi for fi,f in enumerate(F['fl']) if len(f)==3 and cls[fi]=='gap' and len(cur['cl'][cur['cid'][fi]])==4]
    leafof={}
    for b in beta:
        for t,_ in F['adj'][b]: leafof[t]=b
    # chain graph: nodes = Mm edges; each in exactly one square, one triangle
    e2sq={e:s for s,v in sq_nodes.items() for e in v}; e2tr={e:t for t,v in tri_nodes.items() for e in v}
    assert set(e2sq)==set(e2tr)
    seen=set(); stats=collections.Counter()
    for e0 in e2sq:
        if e0 in seen: continue
        cyc=[]; e=e0; via='sq'
        while True:
            seen.add(e); 
            if via=='sq':
                s_=e2sq[e]; o=[x for x in sq_nodes[s_] if x!=e][0]; cyc.append(('sq',s_,e,o)); e=o; via='tr'
            else:
                t_=e2tr[e]; o=[x for x in tri_nodes[t_] if x!=e][0]; cyc.append(('tr',t_,e,o)); e=o; via='sq'
            if e==e0 and via=='sq': break
        nsq=sum(1 for c in cyc if c[0]=='sq')
        # forced orientation: pattern I squares: which node is S
        cap=[]; 
        for c in cyc:
            if c[0]=='sq':
                f1,f2=forced[c[1]][c[2]],forced[c[1]][c[3]]
                cap.append('II' if f1 and f2 else ('in' if f1 else 'out'))   # 'in': entering edge is S-capable only
        nleaf=sum(1 for c in cyc if c[0]=='tr' and c[1] in leafof)
        kinds=''.join(sorted(collections.Counter(cls[c[1]] for c in cyc if c[0]=='sq').elements())) 
        stats[(nsq,tuple(cap),nleaf,tuple(sorted(collections.Counter(cls[c[1]] for c in cyc if c[0]=='sq').items())),tuple(sorted(collections.Counter(cls[c[1]] for c in cyc if c[0]=='tr').items())))]+=1
    print('N',N,'betas',len(beta))
    for k,v in sorted(stats.items(),key=lambda kv:-kv[1]): print(v,k)
for N in (2,3): analyze(N)
