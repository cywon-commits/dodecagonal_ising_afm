import json, sys
from csp import *
from oddgraph import analyse
T=ideal(2); S=Skel(T); Lc=Local(S); keys=S.keys
variants={'m2+1111':{'t':{0:1,1:1,2:0,3:1},'s':{0:0,1:1,2:1}},
          'soft':{'t':{0:1,1:0.3,2:0,3:1.2},'s':{0:0,1:0.7,2:1.5}},
          'sq_only':{'t':{0:0,1:0,2:0,3:0},'s':{0:0,1:1,2:1}},
          'tri_only':{'t':{0:1,1:1,2:0,3:1},'s':{0:0,1:0,2:0}},
          'no_single_tiles':{'t':{0:1,1:0,2:0,3:1},'s':{0:0,1:1,2:1}}}
out={}
for name,w in variants.items():
    best,bt=Lc.search(w,150000,1)
    r=analyse(T,{k:bt[i] for i,k in enumerate(keys)})
    print(name,'penalty',best,Lc.stats(bt),'| exact X',r['X'],'X/V',round(r['X']/S.V,3),'bound (c1+c3)/2+c4:',(r['c1']+r['c3'])/2+r['c4'],'3/4c1+c4:',0.75*r['c1']+r['c4'],flush=True)
    out[name]=bt
json.dump(out,open('csp_variants.json','w'))
