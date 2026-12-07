import sys, collections, math
import numpy as np
from ent import *
def components(nv,gedges):
    par=list(range(nv))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b,_ in gedges: par[f(a)]=f(b)
    comp=collections.defaultdict(list)
    for v in range(nv): comp[f(v)].append(v)
    ce=collections.defaultdict(list)
    for e in gedges: ce[f(e[0])].append(e)
    return comp,ce
def run(n,rule='majority',verbose=True):
    T,fl,typ,edges,ekeys,adj,pos,mi,vpos,gedges,ns,nc=gprime(n,rule)
    comp,ce=components(len(vpos),gedges)
    tot=0.0; hist=collections.Counter(); big=[]
    for r,vs in comp.items():
        loc={v:i for i,v in enumerate(vs)}
        ge=[(loc[a],loc[b],u) for a,b,u in ce[r]]
        vp=[vpos[v] for v in vs]
        if len(vs)==2: 
            cnt=len(ge); tot+=math.log(cnt); hist[(2,cnt)]+=1; continue
        orient,wrap,info=kasteleyn(T,mi,vp,ge)
        assert info['bad']==0,info
        if info['euler']==2:
            lp=pfaffs(vp,ge,orient,[(0,0)]*len(ge))[0]
            tot+=lp; hist[(len(vs),round(math.exp(lp)) if lp<40 else round(lp,3))]+=1
        else:
            lps=pfaffs(vp,ge,orient,wrap); tot+=max(lps); big.append((len(vs),info['euler'],[round(x,3) for x in lps]))
    Nv=len(T.V); Nt=sum(1 for t in typ if t==3)
    if verbose:
        print('n',n,rule,'spins',Nv,'Nt',Nt,'singles',ns,'ln g',round(tot,4),'s/spin',tot/Nv)
        print('  components (size,count):multiplicity',dict(sorted(hist.items())),'wrapping:',big)
    return tot,Nv,hist
if __name__=='__main__':
    run(int(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else 'majority')
