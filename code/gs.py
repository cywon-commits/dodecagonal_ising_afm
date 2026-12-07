import sys, collections, itertools
from st import *
import networkx as nx
def build(T):
    faces={}  # key tuple -> type
    edge_faces=collections.defaultdict(list)
    for k0,z in T.V.items():
        d=T.dirs(z)
        for i in range(len(d)):
            a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
            ka=T.key(z+w[a]); kb=T.key(z+w[b])
            if gp==2: f=tuple(sorted([k0,ka,kb])); cyc=[k0,ka,kb]
            else:
                kc=T.key(z+w[a]+w[b]); f=tuple(sorted([k0,ka,kb,kc])); cyc=[k0,ka,kc,kb]
            if f not in faces:
                faces[f]=len(cyc)
                for j in range(len(cyc)):
                    e=tuple(sorted([cyc[j],cyc[(j+1)%len(cyc)]]))
                    edge_faces[e].append(f)
    return faces,edge_faces
rule=sys.argv[1]; n=int(sys.argv[2]); depth=int(sys.argv[3])
T=Til(1+0j,w[2],[0j])
for it in range(n): T=inflate(T,rule)
faces,ef=build(T)
adj=collections.defaultdict(list)
for e,l in ef.items():
    assert len(l)==2
    adj[l[0]].append((l[1],e)); adj[l[1]].append((l[0],e))
tris=[f for f,t in faces.items() if t==3]
tid={f:i for i,f in enumerate(tris)}
G=nx.Graph()
paths={}
for f in tris:
    # BFS up to depth
    dist={f:0}; prev={}; q=collections.deque([f])
    while q:
        x=q.popleft()
        if dist[x]>=depth: continue
        for y,e in adj[x]:
            if y not in dist:
                dist[y]=dist[x]+1; prev[y]=(x,e); q.append(y)
    for y,dd in dist.items():
        if y!=f and faces[y]==3 and tid[y]>tid[f]:
            G.add_edge(tid[f],tid[y],weight=-dd)
            p=[];x=y
            while x!=f: x,e=prev[x][0],prev[x][1]; p.append(e) if False else None
            # store path edges
            x=y;p=[]
            while x!=f:
                px,e=prev[x]; p.append(e); x=px
            paths[(tid[f],tid[y])]=p
Mt=nx.max_weight_matching(G,maxcardinality=True)
assert 2*len(Mt)==len(tris),(len(Mt),len(tris))
J=collections.Counter()
dh=collections.Counter()
for a,b in Mt:
    a,b=min(a,b),max(a,b)
    dh[len(paths[(a,b)])]+=1
    for e in paths[(a,b)]: J[e]+=1
Jset={e for e,c in J.items() if c%2}
Nf=len(Jset); Nb=len(ef); Nt=len(tris)
print('n',n,'Nt',Nt,'Nb',Nb,'Nf',Nf,'Nf/Nt',Nf/Nt,'pairdist',dict(dh),'E/(J Nb)',-(Nb-2*Nf)/Nb,'E/(J V)',-(Nb-2*Nf)/len(T.V))
# spin consistency
spin={}; ok=True
start=next(iter(T.V)); spin[start]=1; q=collections.deque([start])
while q:
    x=q.popleft(); z=T.V[x]
    for k in T.dirs(z):
        y=T.key(z+w[k]); e=tuple(sorted([x,y]))
        sgn=spin[x]*(1 if e in Jset else -1)
        if y not in spin: spin[y]=sgn; q.append(y)
        elif spin[y]!=sgn: ok=False
print('spin-consistent',ok,'magnetization per site',sum(spin.values())/len(spin))
