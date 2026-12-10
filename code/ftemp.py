"""Free energies of the Ising antiferromagnet on the ideal dodecagonal approximant and on competing
square-triangle crystals; stability of the dodecagonal random-tiling phase."""
import sys, json, math
import numpy as np
from kw import *
SRT=0.12                       # random-tiling entropy per vertex (Widom; Kalugin)
Ks=[0.05*i for i in range(1,61)]
def curve(T):
    N,B=bonds_of(T); out=[]
    for K in Ks:
        res,pref=lnZ_parts(N,B,K); out.append(((pref+max(res))/N,(max(res)-min(res))/N))
    return N,len(B),out
if __name__=='__main__':
    sysm={'ideal2':ideal(2),'ideal3':ideal(3),'tri':triangular(24),'sq':square(24),'sigma':sigma(12),'H':hphase(16)}
    data={}
    for name,T in sysm.items():
        N,Nb,out=curve(T); data[name]=dict(N=N,Nb=Nb,lnz=[o[0] for o in out],spread=[o[1] for o in out])
        print(name,N,Nb,'max spread/N',max(o[1] for o in out),flush=True)
    json.dump(dict(K=Ks,data=data),open('ftemp.json','w'))
