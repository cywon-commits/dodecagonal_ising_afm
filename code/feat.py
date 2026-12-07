import sys, random, collections
import numpy as np
from fast import *
def features(S,tau):
    T=S.T; f=collections.Counter(); seenT=set(); seenS=set()
    for v in range(S.V):
        d=S.D[v]
        for i in range(len(d)):
            a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
            if gp==2:
                key=tuple(sorted((v,S.nbr[v][a],S.nbr[v][b])))
                if key in seenT: continue
                seenT.add(key); q=a%2; f['t%d'%sum(1 for x in key if tau[x]!=q)]+=1
            else:
                u1=S.nbr[v][a]; u2=S.nbr[v][b]; u3=S.nbr[u1][b]
                key=tuple(sorted((v,u1,u2,u3)))
                if key in seenS: continue
                seenS.add(key)
                # sides: v-u1 (parity a), u1-u3 (parity b), u3-u2 (a), u2-v (b)
                sides=[(v,u1,a%2),(u1,u3,b%2),(u3,u2,a%2),(u2,v,b%2)]
                n=[(tau[x]==p)+(tau[y]==p) for x,y,p in sides]
                pat=''.join(map(str,n)); pat=min(pat[i:]+pat[:i] for i in range(4))
                f['s'+pat]+=1
    return f
if __name__=='__main__':
    n=int(sys.argv[1]); N=int(sys.argv[2]); T=ideal(n); S=Skel(T); random.seed(5)
    tmd=majority(T); tm=[tmd[k] for k in S.keys]
    print('majority',dict(features(S,tm)))
    rows=[]; names=['t0','t2','t3','s0202','s1111','s0112','s0121']
    for i in range(N):
        p=random.choice([0.05,0.1,0.2,0.35,0.5])
        tau=[t^(random.random()<p) for t in tm]
        f=features(S,tau); x=S.X(tau); rows.append([f[k] for k in names]+[x])
    A=np.array(rows,float); np.save('feat_rows.npy',A)
    X=A[:,-1]; B=np.c_[A[:,:-1],np.ones(len(A))]
    for cols in ([1,3,4,7],[0,1,2,3,4,7],[1,3,7],[1,7],[3,7]):
        coef,res,_,_=np.linalg.lstsq(B[:,cols],X,rcond=None)
        pred=B[:,cols]@coef
        print([ (names+['const'])[c] for c in cols],np.round(coef,3),'rms',np.sqrt(np.mean((pred-X)**2)))
