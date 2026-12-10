"""Generate triangle + 30-degree-rhombus tilings (the lambda* = 2cos15 tilings of the hard-core square-shoulder
model) with the code of the repository cywon-commits/hardcore_square_shoulder.
Usage: python3 tr_samples.py /path/to/hardcore_square_shoulder ../data/tr_tilings.npz
Stores Cartesian positions P and the box matrix M (columns = periods) for:
  approx   second-order approximant (approx2_sym.npz), ideal-like
  rt_k     uniform random-tiling samples obtained from it by hexagon flips and 12-gon refills
  A, B, rows   crystals (triangular, thin-rhombus lattice, row stacking)"""
import sys, os, time, numpy as np
repo=sys.argv[1]; out=sys.argv[2]; nsamp=int(sys.argv[3]) if len(sys.argv)>3 else 8; gap=int(sys.argv[4]) if len(sys.argv)>4 else 1500
sys.path.insert(0,repo); os.chdir(repo)
import hcss_mc as mc, tiling_mc as TM
class Pre(TM.Tiling):
    def __init__(self,s,box,seed=0):
        self.s=s.copy(); self.box=box.copy(); self.img=np.zeros((len(s),2),np.int64); self.lam=TM.LS
        self.n_pairs=mc.total_count(self.s,*self.box,self.lam); self.rng=np.random.default_rng(seed); self.find_all_dodecagons()
res={}
z=np.load('approx2_sym.npz'); T=Pre(z['s'],z['box'],1); N=len(T.s)
res['approx_P']=T.cart(); res['approx_M']=mc.box_matrix(T.box)
t0=time.time(); nref=0
for k in range(nsamp):
    for sw in range(gap):
        T.flip_sweep(N)
        if T.dod and sw%5==0: nref+=T.refill_move()
    res[f'rt{k}_P']=T.cart(); res[f'rt{k}_M']=mc.box_matrix(T.box)
    print('sample',k,'pairs',T.n_pairs,'dodecagons',len(T.dod),'refills',nref,round(time.time()-t0),'s',flush=True)
for kind in ('A','B','rows'):
    s,box=mc.lattice_state(kind,mc.LAM_STAR,600,scale=1+1e-7,seed=1)
    res[kind+'_P']=mc.cart(s,box); res[kind+'_M']=mc.box_matrix(box)
np.savez_compressed(out,**res)
