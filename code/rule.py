import sys, collections, math, cmath
from lab import *
def run(n, verbose=True):
    L=levels(n); cur=L[n]; prv=L[n-1]
    Fn=cur['F']; Tn=Fn['T']; Fp=prv['F']; Tp=Fp['T']; pcls=prv['cls']
    fidn={f:i for i,f in enumerate(Fn['fl'])}
    # ---- parent-level helpers
    P={}; D={}
    for k0,z in Tp.V.items():
        d=Tp.dirs(z); D[k0]=d; ev=sum(1 for k in d if k%2==0); P[k0]=0 if ev>len(d)-ev else 1
    def nb(v,k): return Tp.key(Tp.V[v]+w[k%12])
    def dr(a,b):
        for k in D[a]:
            if nb(a,k)==b: return k
        raise KeyError
    def maj(a,b): return dr(a,b)%2==P[a]
    def cpos(v): return Tp.V[v]*s
    def kn(z): return Tn.key(z)
    def rv(v,k): k%=12; return kn(cpos(v)+w[k]+w[(k+1)%12])
    def hv(v,k): k%=12; assert k%2==P[v]; return kn(cpos(v)+w[k])
    def face(*ks): return fidn[tuple(sorted(ks))]
    def rho(v,k): k%=12; return face(hv(v,k),rv(v,k-1),rv(v,k))
    def hext(v,k): k%=12; return face(kn(cpos(v)),hv(v,k-1),hv(v,k+1))
    def sidev(a,b,third):   # side vertex of edge a-b inside the tile containing 'third' (a neighbour corner of a)
        d=dr(a,b); t=(dr(a,third)-d)%12
        return rv(a,d) if t in (2,3) else rv(a,d-1)
    def gaptri(a,b,c): return face(sidev(a,b,c),sidev(b,c,a),sidev(c,a,b))
    def inner(c,p,q):   # inner-square vertex at corner c of square, neighbours p,q
        d1,d2=dr(c,p),dr(c,q)
        if (d2-d1)%12==3: return rv(c,d1+1)
        assert (d1-d2)%12==3; return rv(c,d2+1)
    def corner_ring(c,side_to,other):  # ring triangle of c inside square corner, adjacent to side c->side_to
        d1,d2=dr(c,side_to),dr(c,other)
        k=d1+1 if (d2-d1)%12==3 else d1-1
        return rho(c,k)
    # ---- parent squares
    def cyc_of(fi):
        f=Fp['fl'][fi]; z0=Tp.V[f[0]]
        pts=sorted((cmath.phase(Fp['mi'](Tp.V[k]-z0)+z0-Fp['pos'][fi]),k) for k in f); return [k for _,k in pts]
    edge_faces=collections.defaultdict(list)
    for fi,f in enumerate(Fp['fl']):
        c=cyc_of(fi) if len(f)==4 else list(f)
        for i in range(len(c)): edge_faces[frozenset((c[i],c[(i+1)%len(c)]))].append(fi)
    SQ={}
    for fi,f in enumerate(Fp['fl']):
        if len(f)!=4: continue
        c=cyc_of(fi); info=dict(c=c)
        for i in range(4):
            a,b=c[i],c[(i+1)%4]; ma,mb=maj(a,b),maj(b,a)
            if ma and mb: info['MM']=i
            elif not ma and not mb: info['mm']=i
        info['Mm']=[]
        for i in range(4):
            a,b=c[i],c[(i+1)%4]; ma,mb=maj(a,b),maj(b,a)
            if ma!=mb:
                mj,mn=(a,b) if ma else (b,a)
                info['Mm'].append(dict(i=i,maj=mj,min=mn,cap=mj in (c[info['mm']],c[(info['mm']+1)%4])))
        SQ[fi]=info
    def star(fi,i):
        c=SQ[fi]['c']; a,b=c[i],c[(i+1)%4]; pa,nbb=c[(i-1)%4],c[(i+2)%4]
        return face(sidev(a,b,pa),inner(a,b,pa),inner(b,a,nbb))
    def bsingle(mj,mn): return rho(mj,dr(mj,mn))
    def triple_end(fi,corner):
        c=SQ[fi]['c']; i=SQ[fi]['mm']; a,b=c[i],c[(i+1)%4]
        if corner==a: return corner_ring(a,b,c[(i-1)%4])
        assert corner==b; return corner_ring(b,a,c[(i+2)%4])
    M=[]   # (single, target)
    usedb={} # Mm edge frozenset -> True if used by gadget
    Dsq={}   # square fi -> used Mm edge
    # ---- gadgets
    isC=lambda v: sorted((D[v][(i+1)%len(D[v])]-D[v][i])%12 for i in range(len(D[v])))==[2,2,2,3,3] and '33' in ''.join(str((D[v][(i+1)%len(D[v])]-D[v][i])%12) for i in range(len(D[v])))*2
    def third(tri,a,b): return [k for k in Fp['fl'][tri] if k not in (a,b)][0]
    def tri_across(sqfi,a,b):
        l=[x for x in edge_faces[frozenset((a,b))] if x!=sqfi]; assert len(l)==1 and len(Fp['fl'][l[0]])==3; return l[0]
    def use_gamma(g_tri,sqfi,y,h):
        """gamma gap single in parent triangle g_tri uses B-single on Mm edge (y maj,h min) of square sqfi; X=triangle across"""
        X=tri_across(sqfi,y,h); x=third(X,y,h)
        assert set(Fp['fl'][g_tri])>= {y,x}, 'gamma not adjacent'
        gs=gaptri(*Fp['fl'][g_tri])
        M.append((bsingle(y,h),rho(y,dr(y,x)))); M.append((gs,rho(x,dr(x,y))))
        assert sqfi not in Dsq; Dsq[sqfi]=frozenset((y,h))
    ngad=collections.Counter(); gpos=[]
    pcl,pcid=prv['cl'],prv['cid']
    # middle triangle at a C vertex
    def middle(y):
        d=D[y]; 
        for i in range(len(d)):
            if (d[i]-d[i-1])%12==2 and (d[(i+1)%len(d)]-d[i])%12==2:
                a,b=nb(y,d[i-1]),nb(y,d[(i+1)%len(d)])
                # middle triangle contains edge d[i]? triangles: (d[i-1],d[i]) and (d[i],d[i+1]); middle of three: find i with both neighbours gaps 2 on both sides
        tri=[]
        for i in range(len(d)):
            if (d[(i+1)%len(d)]-d[i])%12==2: tri.append((d[i],d[(i+1)%len(d)]))
        # three consecutive triangles; middle is the one whose both edges are shared with other triangles
        for a,b in tri:
            if any(t[1]==a for t in tri) and any(t[0]==b for t in tri):
                return Fp['fid'][tuple(sorted((y,nb(y,a),nb(y,b))))]
    def minedge(y):
        l=[k for k in D[y] if k%2!=P[y]]; assert len(l)==1; return nb(y,l[0])
    # (sq,tri): betas
    done=set()
    for r,m in pcl.items():
        if len(m)!=4: continue
        ctr=[t for t in m if sum(1 for b,_ in Fp['adj'][t] if Fp['typ'][b]==3)==3][0]
        z=list(Fp['fl'][ctr]); y=[minedge(zi) for zi in z]
        leaves={}  # index j -> (leaf face, apex) ; leaf j opposite z_j
        for j in range(3):
            a,b=z[(j+1)%3],z[(j+2)%3]
            lf=[x for x in edge_faces[frozenset((a,b))] if x!=ctr][0]; leaves[j]=(lf,third(lf,a,b))
        def Wsq(i,j):  # square containing z_i,y_i and apex of leaf j
            hj=leaves[j][1]
            l=[x for x in edge_faces[frozenset((z[i],y[i]))] if hj in Fp['fl'][x]]; assert len(l)==1; return l[0]
        def gam(i,j):
            W=Wsq(i,j); c=SQ[W]['c']; h=[k for k in c if k not in (z[i],y[i],leaves[j][1])][0]
            use_gamma(middle(y[i]),W,y[i],h)
        i1,i2,i3=0,1,2
        gam(i1,i2); gam(i3,i2); gam(i2,i1)
        W=Wsq(i3,i1); h1=leaves[i1][1]
        # beta uses b on (z3,h'_1); B-pair on (z2,z3)
        M.append((bsingle(z[i3],h1),rho(z[i3],dr(z[i3],z[i2])))); M.append((gaptri(*z),rho(z[i2],dr(z[i2],z[i3]))))
        assert W not in Dsq; Dsq[W]=frozenset((z[i3],h1))
        for zi,yi in zip(z,y): done.add(frozenset((zi,yi)))
        ngad['beta']+=1; gpos.append(('beta',Fp['pos'][ctr]*s))
    # (sq,sq)
    for y in Tp.V:
        if not isC(y): continue
        y2=minedge(y); e=frozenset((y,y2))
        if e in done: continue
        done.add(e)
        sqs=edge_faces[e]; assert len(sqs)==2 and all(len(Fp['fl'][x])==4 for x in sqs)
        W=sqs[0]; c=SQ[W]['c']
        hp=[k for k in c if k not in (y,y2) and frozenset((k,y)) in edge_faces][0]
        hm=[k for k in c if k not in (y,y2,hp)][0]
        use_gamma(middle(y),W,y,hp)
        Xm=tri_across(W,y2,hm); x2=third(Xm,y2,hm)
        W2=[x for x in edge_faces[frozenset((x2,hm))] if x!=Xm][0]
        use_gamma(middle(y2),W2,x2,hm) if False else None
        # gamma' uses b on (x2,hm): B-pair on (y2,x2): b takes rho(x2->y2), g' takes rho(y2->x2)
        M.append((bsingle(x2,hm),rho(x2,dr(x2,y2)))); M.append((gaptri(*Fp['fl'][middle(y2)]),rho(y2,dr(y2,x2))))
        assert W2 not in Dsq; Dsq[W2]=frozenset((x2,hm))
        ngad['gg']+=1; gpos.append(('gg',(Tp.V[y]+Fp['mi'](Tp.V[y2]-Tp.V[y])/2)*s))
    # ---- squares
    diverted_alpha=set()
    for fi,info in SQ.items():
        c=info['c']; iM=info['MM']; a,b=c[iM],c[(iM+1)%4]
        sstar=star(fi,iM)
        if fi in Dsq:
            rem=[m for m in info['Mm'] if frozenset((m['maj'],m['min']))!=Dsq[fi]]; assert len(rem)==1 and rem[0]['cap'],'D square not end-capable'
            M.append((bsingle(rem[0]['maj'],rem[0]['min']),triple_end(fi,rem[0]['maj'])))
            ta=tri_across(fi,a,b); assert pcls[ta]=='hex'
            M.append((sstar,rho(a,dr(a,b)))); M.append((gaptri(*Fp['fl'][ta]),rho(b,dr(b,a))))
            diverted_alpha.add(ta)
        else:
            caps=[m for m in info['Mm'] if m['cap']]
            if len(caps)==2:
                for m in caps: M.append((bsingle(m['maj'],m['min']),triple_end(fi,m['maj'])))
                M.append((sstar,star(fi,info['mm'])))
            else:
                m3=caps[0]; m2=[m for m in info['Mm'] if not m['cap']][0]
                M.append((bsingle(m3['maj'],m3['min']),triple_end(fi,m3['maj'])))
                # b2 at c3=m2.maj takes attached ring tri of star pair on s3 at its min end (= m2.maj? no: s3 min end)
                c3=m3['min']; assert c3==m2['maj']
                M.append((bsingle(m2['maj'],m2['min']),corner_ring(c3,m3['maj'],m2['min'])))
                M.append((sstar,star(fi,m3['i'])))
    # ---- alpha default
    for fi,f in enumerate(Fp['fl']):
        if len(f)==3 and pcls[fi]=='hex' and fi not in diverted_alpha:
            ctr=[k for k in f if prv['vc'][k][0]=='c'][0] if n-1>=1 else None
            if ctr is None: 
                # level-0 parent: all vertices are 'centres'; assign each triangle to hexagon at its lowest key? handled only for n>=2
                raise SystemExit('n>=2 only')
            o=[k for k in f if k!=ctr]; d1,d2=dr(ctr,o[0]),dr(ctr,o[1])
            k=d1+1 if (d2-d1)%12==2 else d1-1
            M.append((gaptri(*f),hext(ctr,k)))
    # ---- verification
    typ=Fn['typ']; adj=Fn['adj']; cl,cid=cur['cl'],cur['cid']
    singles={m[0] for m in cl.values() if len(m)==1}
    assert len(M)==len(singles),(len(M),len(singles))
    assert {x for x,_ in M}==singles,'singles not covered exactly'
    removed=collections.defaultdict(set)
    for x,y in M:
        assert typ[y]==3 and y not in singles
        sx={b for b,_ in adj[x]}; sy={b for b,_ in adj[y] if typ[b]==4}
        assert sx&sy,'not adjacent via a square'
        assert y not in removed[cid[y]],'target used twice'
        removed[cid[y]].add(y)
    stat=collections.Counter()
    for r,rem in removed.items():
        m=cl[r]; rest=[t for t in m if t not in rem]
        # perfect matchability of rest within cluster (tri-tri adjacency)
        def pm(vs):
            if not vs: return True
            v=vs[0]
            for b,_ in adj[v]:
                if b in vs[1:] and pm([u for u in vs[1:] if u!=b]): return True
            return False
        assert len(m)!=4,'K13 touched'
        assert pm(rest),('cluster not matchable',len(m),len(rem))
        stat[(len(m),len(rem))]+=1
    assert all(r in removed for r,m in cl.items() if len(m)==3),'untouched triple'
    if verbose: print('n',n,'singles',len(singles),'gadgets',dict(ngad),'D squares',len(Dsq),'(cluster size, #removed):',dict(sorted(stat.items())),'-> perfect matching OK')
    return dict(L=L,M=M,Dsq=Dsq,gpos=gpos,singles=singles)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]): run(n)
