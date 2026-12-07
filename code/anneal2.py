import sys, random, math, json, time
from fast import *
src=sys.argv[1]; steps=int(sys.argv[2]); seed=int(sys.argv[3])
T=ideal(2); S=Skel(T); random.seed(seed)
tmd=majority(T); tm=[tmd[k] for k in S.keys]
tau=json.load(open(src))['tau']; x=S.X(tau); best=x; bt=list(tau)
for it in range(steps):
    temp=0.6*(1-it/steps)+0.03
    v=random.randrange(S.V); tau[v]^=1; x2=S.X(tau)
    if x2<=x or random.random()<math.exp(-(x2-x)/temp): x=x2
    else: tau[v]^=1
    if x<best: best=x; bt=list(tau)
json.dump(dict(best=best,tau=bt,V=S.V,agree=sum(1 for a,b in zip(bt,tm) if a==b)),open(f'anneal_cont_{seed}.json','w'))
print('best',best,best/S.V)
