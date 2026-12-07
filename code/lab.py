import sys, collections, math, cmath, itertools
import numpy as np
from st import *
from cert import build
def inflate2(T):
    N=Til(T.P1*s,T.P2*s,[]); vc={}
    for k0,z in T.V.items():
        d=T.dirs(z); ev=sum(1 for k in d if k%2==0); p=0 if ev>len(d)-ev else 1
        c=z*s; N.add(c); vc[N.key(c)]=('c',k0)
        for k in range(12):
            r=c+w[k]+w[(k+1)%12]; N.add(r); vc.setdefault(N.key(r),('r',))
            if k%2==p: h=c+w[k]; N.add(h); vc[N.key(h)]=('h',k0)
    return N,vc
def faces_of(T):
    faces,ef=build(T)
    fl=list(faces); fid={f:i for i,f in enumerate(fl)}
    def mi(dz):
        x,y=T.frac(dz); return dz-round(x)*T.P1-round(y)*T.P2
    pos=[]
    for f in fl:
        z0=T.V[f[0]]; pos.append(z0+sum(mi(T.V[k]-z0) for k in f[1:])/len(f))
    ekeys=list(ef); edges=[(fid[ef[e][0]],fid[ef[e][1]]) for e in ekeys]
    adj=[[] for _ in fl]
    for ei,(a,b) in enumerate(edges): adj[a].append((b,ei)); adj[b].append((a,ei))
    return dict(T=T,fl=fl,fid=fid,pos=pos,edges=edges,ekeys=ekeys,adj=adj,typ=[len(f) for f in fl],mi=mi)
def classify(Fc,vc,Fp):
    """child faces class: hex/ring/gap/star/rsq/isq + parent ref"""
    Tp=Fp['T'] if Fp else None
    pc={}
    if Fp:
        for i,p in enumerate(Fp['pos']): pc[Tp.key(p)]=i
    cls=[None]*len(Fc['fl']); par=[None]*len(Fc['fl'])
    for i,f in enumerate(Fc['fl']):
        kinds=[vc[k][0] for k in f]
        if len(f)==3:
            if 'c' in kinds: cls[i]='hex'; par[i]=[vc[k][1] for k in f if vc[k][0]=='c'][0]
            elif 'h' in kinds: cls[i]='ring'; par[i]=[vc[k][1] for k in f if vc[k][0]=='h'][0]
            else: cls[i]='gs'
        else:
            if 'h' in kinds: cls[i]='rsq'; par[i]=[vc[k][1] for k in f if vc[k][0]=='h'][0]
            else: cls[i]='isq'
    for i,f in enumerate(Fc['fl']):
        if cls[i]=='gs':
            cls[i]='star' if any(cls[b]=='isq' for b,_ in Fc['adj'][i]) else 'gap'
        if cls[i] in ('gap','star','isq') and Fp:
            par[i]=pc.get(Tp.key(Fc['pos'][i]/s))
    return cls,par
def clusters(F):
    typ=F['typ']; p=list(range(len(typ)))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for a,b in F['edges']:
        if typ[a]==3 and typ[b]==3: p[f(a)]=f(b)
    cl=collections.defaultdict(list)
    for i,t in enumerate(typ):
        if t==3: cl[f(i)].append(i)
    cid=[None]*len(typ); 
    for r,m in cl.items():
        for t in m: cid[t]=r
    return cl,cid
def levels(n):
    T=Til(1+0j,w[2],[0j]); F=faces_of(T); out=[dict(F=F,cls=['hex']*len(F['fl']),par=[None]*len(F['fl']))]
    out[0]['cl'],out[0]['cid']=clusters(F)
    for it in range(n):
        T2,vc=inflate2(T); F2=faces_of(T2); cls,par=classify(F2,vc,F)
        cl,cid=clusters(F2)
        out.append(dict(F=F2,cls=cls,par=par,cl=cl,cid=cid,vc=vc)); T=T2; F=F2
    return out
def full_label(L,n):
    """label for each triangle at level n: role string"""
    cur=L[n]; prev=L[n-1]; F=cur['F']; lab=[None]*len(F['fl'])
    for i,t in enumerate(F['typ']):
        if t!=3: lab[i]=cur['cls'][i]; continue
        c=cur['cls'][i]; sz=len(cur['cl'][cur['cid'][i]])
        if c=='hex': lab[i]='hex'
        elif c=='ring':
            if sz==1: lab[i]='Bs'
            elif sz==4: lab[i]='leaf'
            else:
                mates=[b for b,_ in F['adj'][i] if F['typ'][b]==3]
                mc=cur['cls'][mates[0]]
                lab[i]={'ring':'Bp','gap':'gatt%d'%sz,'star':'satt%d'%sz}[mc]
        elif c=='gap':
            if sz==1:
                pcl=prev['cls'][cur['par'][i]]
                lab[i]='G_'+{'hex':'a','gap':'b','star':'g'}[pcl]
            elif sz==4: lab[i]='K'
            else: lab[i]='gap%d'%sz
        else:
            lab[i]='Ss' if sz==1 else 'star%d'%sz
    return lab
if __name__=='__main__':
    n=int(sys.argv[1]); L=levels(n); lab=full_label(L,n)
    print(collections.Counter(lab))
