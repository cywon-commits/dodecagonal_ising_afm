"""Search for orientations tau with prescribed local environments (m of triangles, square patterns)."""
import sys, random, math, json, collections
from fast import *
class Local:
    def __init__(self,S):
        self.S=S; tris={}; sqs={}
        for v in range(S.V):
            d=S.D[v]
            for i in range(len(d)):
                a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
                if gp==2:
                    key=tuple(sorted((v,S.nbr[v][a],S.nbr[v][b]))); tris.setdefault(key,a%2)
                else:
                    u1=S.nbr[v][a]; u2=S.nbr[v][b]; u3=S.nbr[u1][b]
                    key=tuple(sorted((v,u1,u2,u3)))
                    if key not in sqs: sqs[key]=[(v,u1,a%2),(u1,u3,b%2),(u3,u2,a%2),(u2,v,b%2)]
        self.tris=list(tris.items()); self.sqs=list(sqs.values())
        self.vt=collections.defaultdict(list); self.vs=collections.defaultdict(list)
        for i,(k,q) in enumerate(self.tris):
            for v in k: self.vt[v].append(i)
        for i,sd in enumerate(self.sqs):
            for v in {x for x,_,_ in sd}: self.vs[v].append(i)
    def m(self,i,tau):
        k,q=self.tris[i]; return sum(1 for v in k if tau[v]!=q)
    def pat(self,i,tau):
        return tuple((tau[x]==p)+(tau[y]==p) for x,y,p in self.sqs[i])
    def cost_tile(self,kind,i,tau,w):
        if kind=='t': return w['t'][self.m(i,tau)]
        p=self.pat(i,tau); n2=p.count(2)
        return w['s'][n2]
    def total(self,tau,w):
        return sum(self.cost_tile('t',i,tau,w) for i in range(len(self.tris)))+sum(self.cost_tile('s',i,tau,w) for i in range(len(self.sqs)))
    def search(self,w,steps,seed=0,T0=0.5):
        random.seed(seed); V=self.S.V
        tau=[random.randint(0,1) for _ in range(V)]; e=self.total(tau,w); best=e; bt=list(tau)
        for it in range(steps):
            v=random.randrange(V)
            loc=[('t',i) for i in self.vt[v]]+[('s',i) for i in self.vs[v]]
            e0=sum(self.cost_tile(k,i,tau,w) for k,i in loc); tau[v]^=1
            e1=sum(self.cost_tile(k,i,tau,w) for k,i in loc); temp=T0*(1-it/steps)+1e-3
            if e1<=e0 or random.random()<math.exp(-(e1-e0)/temp): e+=e1-e0
            else: tau[v]^=1
            if e<best-1e-9: best=e; bt=list(tau)
        return best,bt
    def stats(self,tau):
        c=collections.Counter()
        for i in range(len(self.tris)): c['t%d'%self.m(i,tau)]+=1
        for i in range(len(self.sqs)): c['sq_n2=%d'%self.pat(i,tau).count(2)]+=1
        return dict(sorted(c.items()))
if __name__=='__main__':
    n=int(sys.argv[1]); T=ideal(n); S=Skel(T); Lc=Local(S)
    print('V',S.V,'T',len(Lc.tris),'S',len(Lc.sqs))
    w={'t':{0:1,1:1,2:0,3:1},'s':{0:0,1:1,2:1}}   # want all m=2, all squares (1,1,1,1)
    for seed in range(3):
        best,bt=Lc.search(w,int(sys.argv[2]),seed); print('violations',best,Lc.stats(bt))
    json.dump(bt,open(f'csp_m2_{n}.json','w'))
