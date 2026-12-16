"""Repeat the main analysis with the supplied aggregated statistics and mask."""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

import numpy as np
from statistics import NormalDist
from masked import make_lower,prove,MAX_DEPTH
from audit import check,direct

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O")
    start,n,count,w,y,v,z=np.loadtxt('grouped.csv',delimiter=',',skiprows=1).T
    f=20+np.arange(839)/32
    m=np.ones_like(f,dtype=int)
    for l,r in np.loadtxt('excluded.csv',delimiter=',',skiprows=1,dtype=int):
        m[l:r+1]=0
    assert sum(m)==sum(count)==783 and sum(n)==len(m)
    assert np.allclose(sum(w),sum(m/(32*f)))
    for i,lo in enumerate(start):
        ix=(f>=lo)&(f<lo+1)
        assert count[i]==sum(m[ix]) and n[i]==ix.sum()
    check(f,m)
    direct(f,m)
    sd=np.sqrt(sum(v))
    print("Y, sigma and ratio",sum(y),sd,sum(y)/sd)
    upper=max(0,sum(y))+NormalDist().inv_cdf(.95)*sd
    print("Y scale and conditional A scale",upper,np.sqrt(upper*.679**2/(1.62e-5*.17)))
    for rho in (-.15,.15):
        sig=np.sqrt(sum(v)+rho*sum(z))
        print("rho and A scale",rho,np.sqrt(NormalDist().inv_cdf(.95)*sig*.679**2/(1.62e-5*.17)))
