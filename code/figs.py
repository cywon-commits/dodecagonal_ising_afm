import sys, collections, math, cmath
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection, LineCollection
from lab import *
import rule
OUT=sys.argv[1] if len(sys.argv)>1 else '.'
n=4
res=rule.run(n,verbose=False); L=res['L']; M=res['M']
cur=L[n]; prv=L[n-1]; F=cur['F']; T=F['T']; Fp=prv['F']; Tp=Fp['T']
cls=cur['cls']; cl,cid=cur['cl'],cur['cid']; adj=F['adj']; typ=F['typ']
def mi(dz): return F['mi'](dz)
def poly(fi,c0):
    f=F['fl'][fi]; pts=[c0+mi(T.V[k]-c0) for k in f]
    ctr=sum(pts)/len(pts); pts.sort(key=lambda p: cmath.phase(p-ctr)); return pts
def near(c0,R): return [i for i,p in enumerate(F['pos']) if abs(mi(p-c0))<R]
def draw(ax,c0,R,color_of,edge='0.35',lw=0.5):
    for i in near(c0,R):
        pts=poly(i,c0); ax.add_patch(Polygon([(p.real-c0.real,p.imag-c0.imag) for p in pts],closed=True,fc=color_of(i),ec=edge,lw=lw))
    ax.set_xlim(-R*0.92,R*0.92); ax.set_ylim(-R*0.92,R*0.92); ax.set_aspect('equal'); ax.axis('off')
def parent_overlay(ax,c0,R,**kw):
    segs=[]
    for a,b in Fp['ekeys']:
        pa=c0+mi(Tp.V[a]*s-c0); pb=pa+F['mi']((Tp.V[b]-Tp.V[a]))*s if False else pa+Fp['mi'](Tp.V[b]-Tp.V[a])*s
        if abs(pa-c0)<R*1.3 or abs(pb-c0)<R*1.3: segs.append([(pa.real-c0.real,pa.imag-c0.imag),(pb.real-c0.real,pb.imag-c0.imag)])
    ax.add_collection(LineCollection(segs,**kw))
# colours (Okabe-Ito)
C=dict(hex='#56B4E9',ring='#E69F00',rsq='#F2F2F2',gap='#009E73',star='#F0E442',isq='#BBBBBB')
# pick centres
vc=cur['vc']
centre=[T.V[k] for k,v in vc.items() if v[0]=='c'][0]
# ---------- Fig 1
fig,ax=plt.subplots(figsize=(6,6))
draw(ax,centre,7.2,lambda i:C[cls[i]])
parent_overlay(ax,centre,7.2,colors='k',linewidths=1.4,linestyles='--')
import matplotlib.patches as mp
ax.legend(handles=[mp.Patch(fc=C[k],ec='0.3',label=l) for k,l in [('hex','hexagon triangle'),('ring','ring triangle'),('rsq','ring square'),('gap','gap triangle'),('star','star triangle'),('isq','inner square')]],loc='upper center',bbox_to_anchor=(0.5,0.02),ncol=3,frameon=False,fontsize=9)
fig.savefig(f'{OUT}/fig_inflation.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_inflation.png',dpi=130,bbox_inches='tight')
# ---------- ground state bonds
singles=res['singles']
taken=collections.defaultdict(set); Jd=[]   # dual edges (face,face)
for x,y in M:
    R=[b for b,_ in adj[x] if typ[b]==4 and any(c==y for c,_ in adj[b])][0]
    Jd+= [(x,R),(R,y)]; taken[cid[y]].add(y)
def pm(vs):
    if not vs: return []
    v=vs[0]
    for b,_ in adj[v]:
        if b in vs[1:]:
            r=pm([u for u in vs[1:] if u!=b])
            if r is not None: return [(v,b)]+r
    return None
for r,m in cl.items():
    if len(m)==1: continue
    if len(m)==4:
        c=[t for t in m if sum(1 for b,_ in adj[t] if typ[b]==3)==3][0]
        Jd+=[(c,t) for t in m if t!=c]; continue
    Jd+=pm([t for t in m if t not in taken[r]])
def shared(a,b):
    ka=set(F['fl'][a])&set(F['fl'][b]); assert len(ka)==2; return tuple(ka)
print('Nf from construction',len(Jd),'expected',sum(1 for t in typ if t==3)//2+len(singles)+sum(1 for m in cl.values() if len(m)==4))
def bonds(ax,c0,R,**kw):
    segs=[]
    for a,b in Jd:
        if abs(mi(F['pos'][a]-c0))<R:
            k1,k2=shared(a,b); p1=c0+mi(T.V[k1]-c0); p2=p1+mi(T.V[k2]-T.V[k1])
            segs.append([(p1.real-c0.real,p1.imag-c0.imag),(p2.real-c0.real,p2.imag-c0.imag)])
    ax.add_collection(LineCollection(segs,**kw))
CS={1:'#D55E00',2:'#B3DDF2',3:'#E69F00',4:'#CC79A7',6:'#8FD3B6'}
def ccol(i): return 'white' if typ[i]==4 else CS[len(cl[cid[i]])]
fig,ax=plt.subplots(figsize=(7,7))
draw(ax,centre,10.5,ccol)
bonds(ax,centre,10.5,colors='k',linewidths=2.6,capstyle='round')
ax.legend(handles=[mp.Patch(fc=CS[k],ec='0.3',label=f'cluster of {k}') for k in (1,2,3,4,6)]+[plt.Line2D([0],[0],color='k',lw=2.6,label='frustrated bond')],loc='upper center',bbox_to_anchor=(0.5,0.02),ncol=3,frameon=False,fontsize=9)
fig.savefig(f'{OUT}/fig_clusters_groundstate.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_clusters_groundstate.png',dpi=130,bbox_inches='tight')
# ---------- Fig 3 gadgets
lab=full_label(L,n)
SC={'Bs':'#D55E00','Ss':'#F0E442','G_a':'#009E73','G_b':'#CC79A7','G_g':'#0072B2'}
def gcol(i):
    if typ[i]==4: return 'white'
    return SC.get(lab[i],'#EDEDED')
fig,axs=plt.subplots(1,2,figsize=(12,6))
for ax,kind,title in zip(axs,('gg','beta'),('(a) square-square $\\mathrm{mm}$ bond','(b) triangle with $m=3$')):
    c0=[p for k,p in res["gpos"] if k==kind][0]; R=8.0 if kind=="gg" else 9.5
    draw(ax,c0,R,gcol)
    parent_overlay(ax,c0,R,colors='0.45',linewidths=1.0,linestyles=':')
    # depleted squares outline
    for fi in res['Dsq']:
        pc=c0+mi(Fp['pos'][fi]*s-c0)
        if abs(pc-c0)<R:
            f=Fp['fl'][fi]; pts=[pc+Fp['mi'](Tp.V[k]-Fp['pos'][fi])*s for k in f]; pts.sort(key=lambda p:cmath.phase(p-pc))
            ax.add_patch(Polygon([(p.real-c0.real,p.imag-c0.imag) for p in pts],closed=True,fc='none',ec='#D55E00',lw=2.2))
    for x,y in M:
        px=c0+mi(F['pos'][x]-c0)
        if abs(px-c0)<R:
            py=px+mi(F['pos'][y]-F['pos'][x])
            ax.annotate('',xy=(py.real-c0.real,py.imag-c0.imag),xytext=(px.real-c0.real,px.imag-c0.imag),arrowprops=dict(arrowstyle='-|>',color='k',lw=1.1,shrinkA=0,shrinkB=0,mutation_scale=9))
    ax.set_title(title,fontsize=11)
axs[0].legend(handles=[mp.Patch(fc=SC[k],ec='0.3',label=l) for k,l in [('Bs','edge single'),('Ss','star single'),('G_a','gap single (hexagon triangle)'),('G_g','gap single $\\gamma$'),('G_b','gap single $\\beta$')]]+[plt.Line2D([0],[0],color='#D55E00',lw=2.2,label='depleted parent square'),plt.Line2D([0],[0],color='k',lw=1.1,marker='>',label='single $\\to$ partner')],loc='upper center',bbox_to_anchor=(1.05,0.03),ncol=4,frameon=False,fontsize=9)
fig.savefig(f'{OUT}/fig_gadgets.pdf',bbox_inches='tight'); fig.savefig(f'{OUT}/fig_gadgets.png',dpi=120,bbox_inches='tight')
