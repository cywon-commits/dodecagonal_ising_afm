"""Exhaustive minimum of X(tau) on the smallest parent approximant (T_1, 13 vertices)."""
import collections, time
from fast import *
from csp import Local
T=ideal(1); S=Skel(T); Lc=Local(S); V=S.V
tmd=majority(T); tm=[tmd[k] for k in S.keys]
hist=collections.Counter(); best=None; t0=time.time(); viol=0
for code in range(2**V):
    tau=[(code>>i)&1 for i in range(V)]; x=S.X(tau); hist[x]+=1
    st=Lc.stats(tau); t3=st.get('t3',0)
    if x < 1.5*V+0.25*t3-1e-9: viol+=1
    if best is None or x<best[0]: best=(x,tau,st)
print('V',V,'majority X',S.X(tm),'histogram',dict(sorted(hist.items())))
print('min X',best[0],'X/V',best[0]/V,'bound 3V/2 =',1.5*V,'stats at min',best[2],'bound violations',viol,'time',round(time.time()-t0))
