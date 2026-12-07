import sys, collections
from st import *
def check(n):
    T=Til(1+0j,w[2],[0j])
    for it in range(n): T=inflate(T,'majority')
    P={};D={};typ={}
    for k0,z in T.V.items():
        d=T.dirs(z); D[k0]=d
        ev=sum(1 for k in d if k%2==0); P[k0]=0 if ev>len(d)-ev else 1
        g=sorted((d[(i+1)%len(d)]-d[i])%12 for i in range(len(d)))
        typ[k0]={(2,)*6:'A',(2,2,2,3,3):'C'}.get(tuple(g))
        if typ[k0]=='C':
            gg=[(d[(i+1)%len(d)]-d[i])%12 for i in range(len(d))]
            s=''.join(map(str,gg+gg)); typ[k0]='C' if '33' in s else 'B'
    assert all(t in 'ABC' for t in typ.values())
    et=collections.Counter(); bad=collections.Counter(); tm=collections.Counter(); S=0; sqpat=collections.Counter()
    for k0,z in T.V.items():
        d=D[k0]
        for i,k in enumerate(d):
            u=T.key(z+w[k])
            a=(k%2==P[k0]); b=(k%2==P[u])
            # faces on both sides at k0
            gl=(d[i]-d[i-1])%12; gr=(d[(i+1)%len(d)]-d[i])%12
            nsq=(gl==3)+(gr==3)
            if k<6:
                t='MM' if a and b else 'mm' if not(a or b) else 'Mm'; et[t]+=1
                if t=='Mm' and nsq!=1: bad['Mm not tri-sq']+=1
            if not a and typ[k0]=='C' and (b or typ[u]!='C' or nsq!=2): bad['C min edge']+=1
        for i in range(len(d)):
            a=d[i]; b=d[(i+1)%len(d)]; gp=(b-a)%12
            ka=T.key(z+w[a]); kb=T.key(z+w[b])
            if gp==2:
                if k0==min(k0,ka,kb): tm[sum(1 for v in (k0,ka,kb) if P[v]!=a%2)]+=1
            else:
                kc=T.key(z+w[a]+w[b]); cyc=[k0,ka,kc,kb]
                if k0==min(cyc):
                    S+=1; pp=[P[v] for v in cyc]
                    if len(set(pp))==1 or pp in ([0,1,0,1],[1,0,1,0]): bad['square pattern']+=1
    nB=sum(1 for t in typ.values() if t=='B')
    print(n,'V',len(T.V),'tri m',dict(sorted(tm.items())),'S',S,'edges',dict(et),'t1==S',tm[1]==S,'Mm==2S',et['Mm']==2*S,'sum m==#B',tm[1]+3*tm[3]==nB,'violations',dict(bad))
for n in range(0,6): check(n)
