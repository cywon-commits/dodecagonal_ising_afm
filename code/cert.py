import sys, collections, pickle
from st import *
def build(T):
    faces={}; ef=collections.defaultdict(list)
    for k0,z in T.V.items():
        d=T.dirs(z)
        for i in range(len(d)):
            a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
            ka=T.key(z+w[a]); kb=T.key(z+w[b])
            if gp==2: cyc=[k0,ka,kb]
            else: cyc=[k0,ka,T.key(z+w[a]+w[b]),kb]
            f=tuple(sorted(cyc))
            if f not in faces:
                faces[f]=len(cyc)
                for j in range(len(cyc)):
                    ef[tuple(sorted([cyc[j],cyc[(j+1)%len(cyc)]]))].append(f)
    return faces,ef
def dual(n,rule='majority'):
    T=Til(1+0j,w[2],[0j])
    for it in range(n): T=inflate(T,rule)
    faces,ef=build(T)
    fl=list(faces); fid={f:i for i,f in enumerate(fl)}
    typ=[faces[f] for f in fl]
    edges=[(fid[l[0]],fid[l[1]]) for e,l in ef.items()]
    ekeys=list(ef.keys())
    adj=[[] for _ in fl]
    for ei,(a,b) in enumerate(edges): adj[a].append((b,ei)); adj[b].append((a,ei))
    # clusters
    par=list(range(len(fl)))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in edges:
        if typ[a]==3 and typ[b]==3: par[f(a)]=f(b)
    cl=collections.defaultdict(list)
    for i,t in enumerate(typ):
        if t==3: cl[f(i)].append(i)
    return T,typ,edges,adj,cl,ekeys
if __name__=='__main__':
    n=int(sys.argv[1])
    T,typ,edges,adj,cl,ekeys=dual(n)
    Nt=sum(1 for t in typ if t==3)
    load=[0.0]*len(edges); val=0.0
    wt={i:0.5 for i,t in enumerate(typ) if t==3}
    c1=c4=0
    Xs=[]
    for r,m in cl.items():
        if len(m)==1:
            c1+=1; wt[m[0]]=1.0
            X={m[0]}|{b for b,_ in adj[m[0]]}
            assert all(typ[b]==4 for b,_ in adj[m[0]])
            Xs.append(X)
        elif len(m)==4:
            c4+=1
            for t in m:
                deg=sum(1 for b,_ in adj[t] if typ[b]==3)
                wt[t]=0.0 if deg==3 else 1.0
            assert sorted(wt[t] for t in m)==[0,1,1,1]
        else: assert len(m) in (2,3,6)
    for t,wv in wt.items():
        val+=wv
        for b,ei in adj[t]: load[ei]+=wv
    for X in Xs:
        val+=0.5
        for a in X:
            for b,ei in adj[a]:
                if b not in X: load[ei]+=0.5
    print('n',n,'Nt',Nt,'c1',c1,'c4',c4,'V_prev*2',2*round(len(T.V)/(7+4*3**.5)),'dual value',val,'= Nt/2+c1+c4:',Nt/2+c1+c4,'max load',max(load),'hist',collections.Counter(load))
    if len(sys.argv)>2:
        import pymatching, numpy as np
        m=pymatching.Matching()
        for ei,(a,b) in enumerate(edges): m.add_edge(a,b,fault_ids={ei},weight=1)
        syn=np.array([1 if t==3 else 0 for t in typ],dtype=np.uint8)
        pred=m.decode(syn)
        print('pymatching Nf',int(pred.sum()))
