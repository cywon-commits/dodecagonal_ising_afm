"""Largest-term Kac-Ward estimate of the free energy (torus) of the two-coupling Ising model on triangle-rhombus tilings and
comparison with the demixed state (triangular lattice + thin-rhombus lattice)."""
import sys, json, math, cmath
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from tr import *
def bonds(t):
    Minv=np.linalg.inv(t.M); out=[]; seen=set()
    for i in range(t.N):
        for j,d,ty in t.nb[i]:
            k=t._key(i,j,d)
            if k in seen: continue
            seen.add(k); wv=Minv@(t.P[i]+d-t.P[j]); out.append((i,j,math.atan2(d[1],d[0]),int(round(wv[0])),int(round(wv[1])),ty))
    return out
def lnz(N,B,KL,K1):
    """K>0 antiferromagnetic. returns (max part per vertex, spread per vertex)"""
    de=[]
    for i,j,a,x,y,ty in B:
        v=-math.tanh(KL if ty=='L' else K1)
        de.append((i,j,a,x,y,v)); de.append((j,i,a+math.pi,-x,-y,v))
    out_of=[[] for _ in range(N)]
    for e,d in enumerate(de): out_of[d[0]].append(e)
    res=[]; n=len(de)
    rows=[];cols=[];base=[];w1=[];w2=[]
    for e,(i,j,a,x,y,v) in enumerate(de):
        for e2 in out_of[j]:
            if e2==(e^1): continue
            da=(de[e2][2]-a+math.pi)%(2*math.pi)-math.pi
            rows.append(e); cols.append(e2); base.append(de[e2][5]*cmath.exp(0.5j*da)); w1.append(de[e2][3]%2); w2.append(de[e2][4]%2)
    base=np.array(base); w1=np.array(w1); w2=np.array(w2)
    for s1,s2 in ((0,0),(1,0),(0,1),(1,1)):
        d=base*(1-2*((s1*w1+s2*w2)%2))
        Mx=sp.identity(n,dtype=complex,format='csc')-sp.csc_matrix((d,(rows,cols)),shape=(n,n))
        u=sl.splu(Mx).U.diagonal(); res.append(0.5*float(np.sum(np.log(np.abs(u)))))
    pref=N*math.log(2)+sum(math.log(math.cosh(KL if b[5]=='L' else K1)) for b in B)
    return (pref+max(res))/N,(max(res)-min(res))/N
def tri_exact(KL,n=600):
    a=(np.arange(n)+0.5)*2*np.pi/n; A,Bm=np.meshgrid(a,a); c=math.cosh(2*KL); s=math.sinh(-2*KL)
    return math.log(2)+0.5*np.mean(np.log(c**3+s**3-s*(np.cos(A)+np.cos(Bm)+np.cos(A+Bm))))
def rhomb_exact(KL,K1,n=600):
    a=(np.arange(n)+0.5)*2*np.pi/n; A,Bm=np.meshgrid(a,a)
    cL,sL,c1,s1=math.cosh(2*KL),math.sinh(-2*KL),math.cosh(2*K1),math.sinh(-2*K1)
    return math.log(2)+0.5*np.mean(np.log(cL*cL*c1+sL*sL*s1-sL*(np.cos(A)+np.cos(Bm))-s1*np.cos(A+Bm)))
if __name__=='__main__':
    S=load()
    if sys.argv[1]=='check':
        tB=S['B']; BB=bonds(tB); tA=S['A']; BA=bonds(tA)
        for KL,K1 in ((0.3,0.3),(0.5,-0.4),(0.6,1.0),(-0.4,0.8),(1.0,0.5)):
            print('K',KL,K1,'B lattice KW',lnz(tB.N,BB,KL,K1),'formula',rhomb_exact(KL,K1),'| A KW',lnz(tA.N,BA,KL,K1)[0],'formula',tri_exact(KL))
        t=S['approx']; Bq=bonds(t)
        for sL,s1,r in ((1,1,0.5),(1,1,2.0),(1,-1,1.0),(-1,1,2.0)):
            K=3.0; p,sp_=lnz(t.N,Bq,sL*K,s1*r*K); e=t.ground(sL,s1*r)[0]
            print('low-T check',sL,s1,r,'psi/K',p/K,'-e0',-e,'spread',sp_)
    else:
        regimes=[('AF,AF r=0',1,0.0),('AF,AF r=0.5',1,0.5),('AF,AF r=1',1,1.0),('AF,AF r=2',1,2.0),('AF,FM r=1',1,-1.0),('FM,AF r=2',-1,2.0)]
        Ks=[0.1*i for i in range(1,31)]; names=['approx','rt0','rt1']; BD={n:bonds(S[n]) for n in names}
        ref=S['approx']; xA=(ref.NA/2)/ref.N; xB=ref.NR/ref.N; out={}
        for lab,sL,r1 in regimes:
            rows_=[]
            for K in Ks:
                KL=sL*K; K1=r1*K
                dem=xA*tri_exact(KL)+xB*rhomb_exact(KL,K1)
                vals=[lnz(S[n].N,BD[n],KL,K1) for n in names]
                rows_.append(dict(K=K,dem=dem,psi=[v[0] for v in vals],spread=[v[1] for v in vals]))
            out[lab]=rows_; json.dump(out,open('tr_kw.json','w'))
            d=[x['dem']-np.mean(x['psi'][1:]) for x in rows_]
            print(lab,'max dpsi(RT)',max(d),'at K',Ks[int(np.argmax(d))],'dpsi at K=1,2,3:',[round(d[i],4) for i in (9,19,29)],flush=True)
