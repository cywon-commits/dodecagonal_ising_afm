"""All-antiferromagnetic model on triangle-rhombus tilings: ground-state energy difference dE(r) (random tiling - demixed)."""
import json, numpy as np
from tr import *
S=load(); ref=S['approx']; xA=(ref.NA/2)/ref.N; xB=ref.NR/ref.N
rs=[round(0.05*i,2) for i in range(0,31)]
out=[]
for r in rs:
    dem=xA*(-1.0)+xB*(-(2+r)+2*min(r,1.0))
    g=[S[f'rt{k}'].ground(1,r) for k in range(8)]; ga=S['approx'].ground(1,r)
    e=np.array([x[0] for x in g]); n1=np.array([x[2] for x in g])/ref.NR
    out.append(dict(r=r,dE=float(e.mean()-dem),sd=float(e.std()),dE_approx=ga[0]-dem,f1=float(n1.mean()),f1_approx=ga[2]/ref.NR))
    print('r %.2f dE(RT) %.4f +- %.4f  approx %.4f  frustrated diagonals: RT %.3f approx %.3f'%(r,out[-1]['dE'],out[-1]['sd'],out[-1]['dE_approx'],out[-1]['f1'],out[-1]['f1_approx']))
json.dump(out,open('tr_r.json','w'))
print('per-sample excess frustrated bonds at r=2:',[ (S[f'rt{k}'].ground(1,2.0)[1]-(ref.NA+2*ref.NR)//2, S[f'rt{k}'].ground(1,2.0)[2]) for k in range(8)])
