import cmath, math, sys, collections, json
w=[cmath.exp(1j*math.pi*k/6) for k in range(12)]
s=2+math.sqrt(3)
M=10**6
class Til:
    def __init__(self,P1,P2,pts):
        self.P1,self.P2=P1,P2
        self.det=(P1.real*P2.imag-P1.imag*P2.real)
        self.V={}
        for z in pts: self.add(z)
    def frac(self,z):
        x=(z.real*self.P2.imag-z.imag*self.P2.real)/self.det
        y=(self.P1.real*z.imag-self.P1.imag*z.real)/self.det
        return x,y
    def key(self,z):
        x,y=self.frac(z)
        return (round((x%1)*M)%M, round((y%1)*M)%M)
    def add(self,z):
        k=self.key(z)
        if k not in self.V: self.V[k]=z
    def dirs(self,z):
        return [k for k in range(12) if self.key(z+w[k]) in self.V]
def inflate(T,rule):
    N=Til(T.P1*s,T.P2*s,[])
    import random
    for k0,z in T.V.items():
        d=T.dirs(z)
        ev=sum(1 for k in d if k%2==0); od=len(d)-ev
        assert len(d) in (5,6), d
        if rule=='majority': p=0 if ev>od else 1
        elif rule=='uniform': p=0
        elif rule=='minority': p=1 if ev>od else 0
        else: p=random.randint(0,1)
        c=z*s
        N.add(c)
        for k in range(12):
            N.add(c+w[k]+w[(k+1)%12])
            if k%2==p: N.add(c+w[k])
    return N
def analyze(T):
    tris={}; nsq=0; vt=collections.Counter()
    edge_tri=collections.defaultdict(list)
    for k0,z in T.V.items():
        d=T.dirs(z)
        gaps=[(d[(i+1)%len(d)]-d[i])%12 for i in range(len(d))]
        assert all(g in (2,3) for g in gaps),(d,gaps)
        # vertex type canonical
        g=''.join(map(str,gaps)); vt[min(g[i:]+g[:i] for i in range(len(g)))]+=1
        for i,gp in enumerate(gaps):
            if gp==3: nsq+=1
            else:
                a=T.key(z+w[d[i]]); b=T.key(z+w[d[(i+1)%len(d)]])
                t=tuple(sorted([k0,a,b]))
                tris[t]=1
    nsq//=4
    tl=list(tris); idx={t:i for i,t in enumerate(tl)}
    par=list(range(len(tl)))
    def f(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for t in tl:
        for e in ((t[0],t[1]),(t[0],t[2]),(t[1],t[2])):
            edge_tri[e].append(idx[t])
    for e,l in edge_tri.items():
        if len(l)==2: par[f(l[0])]=f(l[1])
    cs=collections.Counter(f(i) for i in range(len(tl)))
    hist=collections.Counter(cs.values())
    return len(T.V),nsq,len(tl),dict(sorted(hist.items())),dict(vt)
if __name__=='__main__':
    rule=sys.argv[1]; n=int(sys.argv[2])
    import random; random.seed(1)
    L=int(sys.argv[3]) if len(sys.argv)>3 else 1
    pts=[a+b*w[2] for a in range(L) for b in range(L)]
    T=Til(L+0j,L*w[2],pts)
    for it in range(n+1):
        V,S,Tn,h,vt=analyze(T)
        print(it,'V',V,'S',S,'T',Tn,'T/S',Tn/S if S else None,'clusters',h,'vt',vt,flush=True)
        if it<n: T=inflate(T,rule)
