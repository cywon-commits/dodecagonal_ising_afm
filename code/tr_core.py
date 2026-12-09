"""Core-contact (rhombus short diagonal) network of triangle-rhombus tilings: components, odd cycles."""
import collections, numpy as np
from tr import *
def core_components(t):
    adj=collections.defaultdict(list)
    for i in range(t.N):
        for j,d,ty in t.nb[i]:
            if ty=='1': adj[i].append(j)
    comp=[-1]*t.N; col=[0]*t.N; sizes=[]; odd=[]; nc=0
    for s0 in range(t.N):
        if comp[s0]>=0: continue
        comp[s0]=nc; st=[s0]; n=0; bad=False
        while st:
            x=st.pop(); n+=1
            for y in adj[x]:
                if comp[y]<0: comp[y]=nc; col[y]=1-col[x]; st.append(y)
                elif col[y]==col[x]: bad=True
        sizes.append(n); odd.append(bad); nc+=1
    deg=collections.Counter(len(adj[i]) for i in range(t.N))
    return comp,col,sizes,odd,deg
if __name__=='__main__':
    S=load()
    for n in ('approx','rt0','rt1','rt2','rt3','rt4','rt5','rt6','rt7','rows','B'):
        t=S[n]; comp,col,sizes,odd,deg=core_components(t)
        h=collections.Counter(sizes); big=max(sizes)
        print(n,'N',t.N,'components',len(sizes),'largest',big,'(%.3f)'%(big/t.N),'odd-cycle comps',sum(odd),'core degree',dict(sorted(deg.items())),'sizes',dict(sorted(h.items())[:8]),'...' if len(h)>8 else '')
