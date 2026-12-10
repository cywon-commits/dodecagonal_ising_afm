"""Ising free energy on periodic square-triangle tilings from Kac-Ward determinants on the torus.
lnZ_parts returns the four terms; ftemp.py uses the largest one (an estimate, not the signed sum: see kw_signed.py).
H = J sum s_i s_j (J>0 antiferromagnetic); K = J/k_B T."""
import sys, math, cmath, itertools
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from st import *
def bonds_of(T):
    """list of (i,j,angle,wrap1,wrap2) for each bond once"""
    keys=list(T.V); vid={k:i for i,k in enumerate(keys)}; out=[]
    for k0 in keys:
        z=T.V[k0]
        for k in range(6):
            z2=z+w[k]; k2=T.key(z2)
            if k2 in T.V:
                x,y=T.frac(z2-T.V[k2]); out.append((vid[k0],vid[k2],math.pi*k/6,round(x),round(y)))
    return len(keys),out
def lnZ_parts(N,B,K,afm=True):
    """returns list of four ln P (Kac-Ward 'Pfaffians') and the prefactor; Z ~ 2^N cosh^Nb * combination"""
    v=-math.tanh(K) if afm else math.tanh(K)
    nb=len(B); de=[]   # directed edges: (from,to,angle,w1,w2)
    for i,j,a,x,y in B:
        de.append((i,j,a,x,y)); de.append((j,i,a+math.pi,-x,-y))
    out_of=[[] for _ in range(N)]
    for e,(i,j,a,x,y) in enumerate(de): out_of[i].append(e)
    res=[]
    for s1,s2 in ((0,0),(1,0),(0,1),(1,1)):
        r=[];c=[];d=[]
        for e,(i,j,a,x,y) in enumerate(de):
            for e2 in out_of[j]:
                if e2==(e^1): continue
                a2=de[e2][2]; da=(a2-a+math.pi)%(2*math.pi)-math.pi
                sgn=(-1)**((s1*de[e2][3]+s2*de[e2][4])%2)
                r.append(e); c.append(e2); d.append(v*sgn*cmath.exp(0.5j*da))
        M=sp.identity(2*nb,dtype=complex,format='csc')-sp.csc_matrix((d,(r,c)),shape=(2*nb,2*nb))
        lu=sl.splu(M); u=lu.U.diagonal()
        res.append(0.5*float(np.sum(np.log(np.abs(u)))))
    pref=N*math.log(2)+nb*math.log(math.cosh(K))
    return res,pref
def lnZ(N,B,K,afm=True,combine=True):
    res,pref=lnZ_parts(N,B,K,afm)
    if not combine: return pref+max(res)
    m=max(res); p=[math.exp(x-m) for x in res]
    cands=[0.5*(sum(p)-2*p[i]) for i in range(4)]
    return pref+m+math.log(cands[0]),[pref+m+math.log(c) if c>0 else None for c in cands]
def brute(N,B,K):
    s=((np.arange(2**N)[:,None]>>np.arange(N))&1)*2-1
    E=np.zeros(2**N)
    for i,j,a,x,y in B: E+=s[:,i]*s[:,j]
    return math.log(np.sum(np.exp(-K*E)))
# ---- tilings
def ideal(n):
    T=Til(1+0j,w[2],[0j])
    for it in range(n): T=inflate(T,'majority')
    return T
def triangular(L): return Til(L+0j,L*w[2],[a+b*w[2] for a in range(L) for b in range(L)])
def square(L): return Til(L+0j,L*w[3],[a+b*w[3] for a in range(L) for b in range(L)])
def hphase(L): return Til(L+0j,L*(w[2]+w[3]),[a+b*(w[2]+w[3])+c*w[3] for a in range(L) for b in range(L) for c in (0,1)])
def sigma(L):
    A=w[0]+w[1]; Bv=w[3]+w[4]
    base=[0j,w[10],w[8],w[8]+w[9]]
    return Til(L*A,L*Bv,[p+a*A+b*Bv for p in base for a in range(L) for b in range(L)])
def vertex_types(T):
    import collections
    c=collections.Counter()
    for k,z in T.V.items():
        d=T.dirs(z); g=[(d[(i+1)%len(d)]-d[i])%12 for i in range(len(d))]; s_=''.join(map(str,g)); c[min(s_[i:]+s_[:i] for i in range(len(s_)))]+=1
    return dict(c)
def counts(T):
    """N, Nb, Nt, Ns, Ntt, Nss, P3 (paths of three triangles), N12 (triangles with 1 or 2 triangle neighbours)"""
    from cert import build
    import collections
    faces,ef=build(T); deg=collections.Counter(); ntt=nss=0
    for e,l in ef.items():
        a,b=faces[l[0]],faces[l[1]]
        if a==3 and b==3: ntt+=1; deg[l[0]]+=1; deg[l[1]]+=1
        elif a==4 and b==4: nss+=1
    nt=sum(1 for f in faces.values() if f==3); ns=len(faces)-nt
    p3=sum(d*(d-1)//2 for d in deg.values()); n12=sum(1 for d in deg.values() if d in (1,2))
    return dict(N=len(T.V),Nb=len(ef),Nt=nt,Ns=ns,Ntt=ntt,Nss=nss,P3=p3,N12=n12)
if __name__=='__main__':
    for name,T in (('tri',triangular(4)),('sq',square(4)),('H',hphase(3)),('sigma',sigma(2)),('ideal2',ideal(2))):
        print(name,vertex_types(T),counts(T))
    for name,T in (('sigma2',sigma(2)),):
        N,B=bonds_of(T)
        for K in (0.3,1.2): print(name,K,brute(N,B,K),lnZ(N,B,K)[0])
    # high-temperature series check on the ideal approximant
    T=ideal(2); c=counts(T); N,B=bonds_of(T)
    for K in (0.02,0.04,0.08):
        v=-math.tanh(K); val,_=lnZ(N,B,K); pref=N*math.log(2)+len(B)*math.log(math.cosh(K))
        r=val-pref
        s3=c['Nt']*v**3; s4=(c['Ns']+c['Ntt'])*v**4; s5=(3*c['Nt']-2*c['Ntt']+c['P3'])*v**5
        print('K',K,'ln Xi',r,'order3',s3,'through4',s3+s4,'through5',s3+s4+s5,'residual/v^6',(r-s3-s4-s5)/v**6)
