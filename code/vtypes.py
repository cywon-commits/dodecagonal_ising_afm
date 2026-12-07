import sys, collections
from st import *
n=int(sys.argv[1])
T=Til(1+0j,w[2],[0j])
for it in range(n): T=inflate(T,'majority')
P={}; D={}
for k0,z in T.V.items():
    d=T.dirs(z); D[k0]=d
    ev=sum(1 for k in d if k%2==0); P[k0]=0 if ev>len(d)-ev else 1
V=len(T.V)
et=collections.Counter(); tri=collections.Counter(); sq=collections.Counter()
seenT=set(); seenS=set()
for k0,z in T.V.items():
    d=D[k0]
    for k in d:
        u=T.key(z+w[k])
        if k<6:
            a=(k%2==P[k0]); b=(k%2==P[u])
            # adjacent faces
            et[('MM' if a and b else 'mm' if not a and not b else 'Mm')]+=1
    for i in range(len(d)):
        a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
        ka=T.key(z+w[a]); kb=T.key(z+w[b])
        if gp==2:
            f=tuple(sorted([k0,ka,kb]))
            if f in seenT: continue
            seenT.add(f); q=a%2
            m=sum(1 for v in f if P[v]!=q); tri[m]+=1
        else:
            kc=T.key(z+w[a]+w[b]); cyc=[k0,ka,kc,kb]
            f=tuple(sorted(cyc))
            if f in seenS: continue
            seenS.add(f)
            # side i between cyc[i],cyc[i+1]; side parity: side0 direction a
            par=[a%2,b%2,a%2,b%2]
            sizes=[]
            for j in range(4):
                v1,v2=cyc[j],cyc[(j+1)%4]
                sizes.append(1+(P[v1]!=par[j])+(P[v2]!=par[j]))
            # canonical
            c=min(tuple(sizes[j:]+sizes[:j]) for j in range(4)); c=min(c,min(tuple((sizes[::-1])[j:]+(sizes[::-1])[:j]) for j in range(4)))
            sq[c]+=1
print('V',V,'edges',dict(et),'tri m',dict(sorted(tri.items())),'sq',dict(sq))
