import json, math, numpy as np
from ftemp import SRT
d=json.load(open('ftemp.json')); Ks=np.array(d['K']); D=d['data']
def tri_exact(K,n=800):
    a=(np.arange(n)+0.5)*2*np.pi/n; A,B=np.meshgrid(a,a); c=math.cosh(2*K); s=math.sinh(-2*K)
    return math.log(2)+0.5*np.mean(np.log(c**3+s**3-s*(np.cos(A)+np.cos(B)+np.cos(A+B))))
def sq_exact(K,n=800):
    a=(np.arange(n)+0.5)*2*np.pi/n; A,B=np.meshgrid(a,a)
    return math.log(2)+0.5*np.mean(np.log(math.cosh(2*K)**2-math.sinh(2*K)*(np.cos(A)+np.cos(B))))
s3=math.sqrt(3); xt=1/(1+s3/2); xs=1-xt; xsig=2*xs; xt2=1-xsig
tri=np.array([tri_exact(K) for K in Ks]); sq=np.array([sq_exact(K) for K in Ks])
sig=np.array(D['sigma']['lnz']); qc=np.array(D['ideal3']['lnz']); qc2=np.array(D['ideal2']['lnz'])
sep=xt*tri+xs*sq; sgt=xsig*sig+xt2*tri
rows=[]
print(' T/J    K   psi_QC  sep-QC  sig+tri-QC  (K^4 term)')
for i,K in enumerate(Ks):
    rows.append((1/K,K,qc[i],sep[i]-qc[i],sgt[i]-qc[i]))
    if i%3==1 or 0.5<K<1.3: print('%5.2f %4.2f %8.5f %8.5f %8.5f   %8.5f'%(1/K,K,qc[i],sep[i]-qc[i],sgt[i]-qc[i],(2*xs-6/181)*math.tanh(K)**4))
def cross(diff):
    for i in range(len(Ks)-1):
        if (diff[i]-SRT)*(diff[i+1]-SRT)<0:
            k=Ks[i]+(SRT-diff[i])/(diff[i+1]-diff[i])*(Ks[i+1]-Ks[i]); return k
print('fractions',xt,xs,xsig,xt2)
for name,diff in (('separated tri+sq',sep-qc),('sigma+tri',sgt-qc),('best',np.maximum(sep,sgt)-qc)):
    k=cross(diff); print(name,'K*',k,'T*/J',None if k is None else 1/k)
print('size check ideal2-ideal3 max |dpsi|',np.max(np.abs(qc2-qc)))
json.dump(dict(K=list(Ks),qc=list(qc),sep=list(sep),sgt=list(sgt),tri=list(tri),sq=list(sq),sig=list(sig)),open('tstar.json','w'))
