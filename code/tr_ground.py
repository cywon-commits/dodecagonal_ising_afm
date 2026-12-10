"""T=0 energies on triangle-rhombus tilings versus the demixed state (triangular + thin-rhombus lattice)."""
import json, numpy as np
from tr import *
S=load(); rs=[0,0.25,0.5,0.75,1.0,1.25,1.5,2.0,3.0]
ref=S['approx']; xA=(ref.NA/2)/ref.N; xB=ref.NR/ref.N
out={}
for name,(sL,s1) in (('AF_lam,AF_1',(1,1)),('AF_lam,FM_1',(1,-1)),('FM_lam,AF_1',(-1,1))):
    print('\n',name,' (energies per vertex in units of |J_lam|; r=|J_1|/|J_lam|)')
    print('   r    e_A     e_B    demixed  approx-dem  RT-dem(mean,sd)  rows-dem*  | frustrated fraction RT: edges, diagonals')
    rows_=[]
    for r in rs:
        eA=S['A'].ground(sL,s1*r)[0]; eB=S['B'].ground(sL,s1*r)[0]; dem=xA*eA+xB*eB
        ea=S['approx'].ground(sL,s1*r)[0]
        rt=[S[f'rt{k}'].ground(sL,s1*r) for k in range(8)]; er=np.array([x[0] for x in rt])
        rw=S['rows']; xAr=(rw.NA/2)/rw.N; xBr=rw.NR/rw.N; erow=rw.ground(sL,s1*r)[0]-(xAr*eA+xBr*eB)
        fl=np.mean([x[1] for x in rt])/ref.NL; f1=np.mean([x[2] for x in rt])/ref.NR
        print('%5.2f %7.4f %7.4f %8.4f  %8.4f   %8.4f %6.4f   %8.4f   | %.4f %.4f'%(r,eA,eB,dem,ea-dem,er.mean()-dem,er.std(),erow,fl,f1))
        rows_.append(dict(r=r,eA=eA,eB=eB,dem=dem,approx=ea-dem,rt=float(er.mean()-dem),rt_sd=float(er.std()),rows=erow,fL=fl,f1=f1))
    out[name]=rows_
json.dump(dict(xA=xA,xB=xB,data=out),open('tr_ground.json','w'))
print('\nvertex fractions demixed: triangular',xA,'rhombic',xB)
