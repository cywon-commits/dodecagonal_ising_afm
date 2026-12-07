import sys, collections, itertools, math, cmath
import numpy as np
from st import *
from cert import build
def make(n,rule='majority'):
    T=Til(1+0j,w[2],[0j])
    for it in range(n): T=inflate(T,rule)
    faces,ef=build(T)
    fl=list(faces); fid={f:i for i,f in enumerate(fl)}
    typ=[faces[f] for f in fl]
    ekeys=list(ef.keys())
    edges=[(fid[ef[e][0]],fid[ef[e][1]]) for e in ekeys]
    adj=[[] for _ in fl]
    for ei,(a,b) in enumerate(edges): adj[a].append((b,ei)); adj[b].append((a,ei))
    def mi(dz):
        x,y=T.frac(dz); return dz-round(x)*T.P1-round(y)*T.P2
    pos=[]
    for f in fl:
        z0=T.V[f[0]]; c=z0+sum(mi(T.V[k]-z0) for k in f[1:])/len(f); pos.append(c)
    return T,fl,typ,edges,ekeys,adj,pos,mi
def gprime(n,rule='majority'):
    T,fl,typ,edges,ekeys,adj,pos,mi=make(n,rule)
    par=list(range(len(fl)))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in edges:
        if typ[a]==3 and typ[b]==3: par[f(a)]=f(b)
    cl=collections.defaultdict(list)
    for i,t in enumerate(typ):
        if t==3: cl[f(i)].append(i)
    singles=set(m[0] for m in cl.values() if len(m)==1)
    centers=set()
    for m in cl.values():
        if len(m)==4:
            for t in m:
                if sum(1 for b,_ in adj[t] if typ[b]==3)==3: centers.add(t)
    # G' vertices
    vid={}; vpos=[]
    def addv(name,p):
        vid[name]=len(vpos); vpos.append(p)
    for i,t in enumerate(typ):
        if t==3 and i not in centers: addv(i,pos[i])
    gedges=[]  # (va,vb,dual edge ids used)
    for c in centers:
        ls=[(b,ei) for b,ei in adj[c]]
        for b,ei in ls:
            d=mi(pos[b]-pos[c]); addv((c,b),pos[c]+0.15*d/abs(d))
            gedges.append((vid[(c,b)],vid[b],(ei,)))
        for (b1,_),(b2,_) in itertools.combinations(ls,2):
            gedges.append((vid[(c,b1)],vid[(c,b2)],()))
    for ei,(a,b) in enumerate(edges):
        if typ[a]==3 and typ[b]==3 and a not in centers and b not in centers:
            gedges.append((vid[a],vid[b],(ei,)))
    for x in singles:
        for R,e1 in adj[x]:
            assert typ[R]==4
            for y,e2 in adj[R]:
                if y==x: continue
                if typ[y]==3:
                    assert y not in singles and y not in centers
                    gedges.append((vid[x],vid[y],(e1,e2)))
    return T,fl,typ,edges,ekeys,adj,pos,mi,vpos,gedges,len(singles),len(centers)
def kasteleyn(T,mi,vpos,gedges):
    nv=len(vpos)
    # reduce positions
    red=[]; 
    for p in vpos:
        x,y=T.frac(p); red.append(p-math.floor(x)*T.P1-math.floor(y)*T.P2)
    disp=[]; wrap=[]
    for a,b,_ in gedges:
        d=mi(red[b]-red[a]); disp.append(d)
        x,y=T.frac(red[b]-red[a]-d); wrap.append((round(x),round(y)))
    nb=[[] for _ in range(nv)]
    for ei,(a,b,_) in enumerate(gedges):
        nb[a].append((cmath.phase(disp[ei]),ei,b,+1)); nb[b].append((cmath.phase(-disp[ei]),ei,a,-1))
    idx={}
    for v in range(nv):
        nb[v].sort()
        for i,(ang,ei,b,sg) in enumerate(nb[v]): idx[(v,ei)]=i
    # faces: half-edge (ei,sg): from a to b if sg=+1
    visited=set(); facelist=[]
    for ei0 in range(len(gedges)):
        for sg0 in (+1,-1):
            if (ei0,sg0) in visited: continue
            fc=[]; ei,sg=ei0,sg0
            while (ei,sg) not in visited:
                visited.add((ei,sg)); fc.append((ei,sg))
                a,b,_=gedges[ei]; head=b if sg==1 else a
                i=idx[(head,ei)]
                ang,e2,b2,s2=nb[head][(i-1)%len(nb[head])]
                ei,sg=e2,s2
            facelist.append(fc)
    E=len(gedges); F=len(facelist)
    # orientation of traversal: signed area of a face
    areas=[]
    for fc in facelist:
        p=0j; A=0.0
        for ei,sg in fc:
            d=disp[ei]*sg; A+= (p.real*d.imag-p.imag*d.real)/2 + 0; p+=d
        areas.append((A,abs(p)))
    ccw=sum(1 for A,c in areas if A>0); 
    # dual graph for orientation solve
    eface=collections.defaultdict(list)
    for fi,fc in enumerate(facelist):
        for ei,sg in fc: eface[ei].append((fi,sg))
    orient=[1]*E  # +1 means a->b
    # spanning tree of dual
    seen=[False]*F; parent=[None]*F; order=[]
    fadj=[[] for _ in range(F)]
    for ei,l in eface.items():
        assert len(l)==2
        (f1,s1),(f2,s2)=l
        if f1!=f2: fadj[f1].append((f2,ei)); fadj[f2].append((f1,ei))
    stack=[0]; seen[0]=True
    while stack:
        x=stack.pop(); order.append(x)
        for y,ei in fadj[x]:
            if not seen[y]: seen[y]=True; parent[y]=(x,ei); stack.append(y)
    assert all(seen)
    trav_ccw = ccw>F/2
    def along(fi):
        return sum(1 for ei,sg in facelist[fi] if orient[ei]*sg==1)
    def ok(fi):
        L=len(facelist[fi]); al=along(fi)
        cw = (L-al) if trav_ccw else al
        return cw%2==1
    for x in reversed(order):
        if parent[x] is None: continue
        if not ok(x): orient[parent[x][1]]*=-1
    bad=sum(1 for fi in range(F) if not ok(fi))
    info=dict(V=nv,E=E,F=F,euler=nv-E+F,ccw=ccw,bad=bad,openfaces=sum(1 for A,c in areas if c>1e-6))
    return orient,wrap,info
def pfaffs(vpos,gedges,orient,wrap):
    import scipy.sparse as sp, scipy.sparse.linalg as sl
    nv=len(vpos); res=[]
    for s1,s2 in ((0,0),(1,0),(0,1),(1,1)):
        r=[];c=[];v=[]
        for ei,(a,b,_) in enumerate(gedges):
            val=orient[ei]*((-1)**(s1*wrap[ei][0]+s2*wrap[ei][1]))
            r+= [a,b]; c+=[b,a]; v+=[val,-val]
        K=sp.csc_matrix((v,(r,c)),shape=(nv,nv),dtype=float)
        try:
            lu=sl.splu(K); d=lu.U.diagonal()
            res.append(0.5*np.sum(np.log(np.abs(d))))
        except RuntimeError: res.append(-np.inf)
    return res
if __name__=='__main__':
    n=int(sys.argv[1]); rule=sys.argv[2] if len(sys.argv)>2 else 'majority'
    T,fl,typ,edges,ekeys,adj,pos,mi,vpos,gedges,ns,nc=gprime(n,rule)
    orient,wrap,info=kasteleyn(T,mi,vpos,gedges)
    lp=pfaffs(vpos,gedges,orient,wrap)
    Nv=len(T.V); Nt=sum(1 for t in typ if t==3)
    print('n',n,'spins',Nv,'Nt',Nt,info,'lnPf',[round(x,4) for x in lp],'s/spin',max(lp)/Nv,'s/tri',max(lp)/Nt, 'exp',[round(math.exp(x),3) for x in lp] if max(lp)<30 else '')
