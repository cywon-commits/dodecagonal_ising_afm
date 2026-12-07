import sys, random, math, json, time
from fast import *
n=int(sys.argv[1]); sign=int(sys.argv[2]); steps=int(sys.argv[3]); seed=int(sys.argv[4])
T=ideal(n); S=Skel(T); random.seed(seed)
tmd=majority(T); tm=[tmd[k] for k in S.keys]
tau=[random.randint(0,1) for _ in range(S.V)] if seed>0 else list(tm)
x=S.X(tau); best=x; bt=list(tau); t0=time.time()
for it in range(steps):
    temp=1.0*(1-it/steps)+0.05
    v=random.randrange(S.V); tau[v]^=1; x2=S.X(tau)
    if sign*(x2-x)<=0 or random.random()<math.exp(-sign*(x2-x)/temp): x=x2
    else: tau[v]^=1
    if sign*(x-best)<0: best=x; bt=list(tau)
    if it%200==0: print(it,x,best,time.time()-t0,flush=True)
agree=sum(1 for a,b in zip(bt,tm) if a==b)
json.dump(dict(best=best,tau=bt,V=S.V,agree=agree),open(f'anneal_{n}_{sign}_{seed}.json','w'))
print('best',best,'V',S.V,'X/V',best/S.V,'agree with majority',agree)
