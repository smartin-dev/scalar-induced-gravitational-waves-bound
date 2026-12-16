"""Audit masked.py with Python big integers and a separate numerical check.

The second check evaluates the original Kohri--Terada integrand at bin centres.
These are same-project tests, not an external validation of the detector model.
"""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

from pathlib import Path
import math
import argparse
import numpy as np
import masked as test

def check(f,m):
    bins=[int(32*x) for x,flag in zip(f,m) if flag]
    fast=test.make_lower(bins)
    S,R=test.S,test.R
    h=[test.h2_floor(k) for k in range(2*S+1)]
    # Numerical consistency check on all non-singular logarithm table entries.
    for k in range(2*S):
        if k==S: continue
        x=k/S
        assert h[k]/R<=max(x*math.log((1+x)/abs(1-x))-2,0)**2+1e-12
    def audit(i,j,n):
        # Re-evaluate the integer sums without fixed-width arithmetic.
        l_b=S if i==j else S*(j*j+(i+1)**2)//(2*j*(i+1))
        u_b=(S*(i*i+(j+1)**2)+2*i*(j+1)-1)//(2*i*(j+1))
        total=0
        for z in bins:
            bot=2*i*j*1280**2
            hi=max(0,(S*(3*((2*z+1)*n)**2-1280**2*(i*i+j*j))+bot-1)//bot)
            lo=max(0,S*(3*((2*z-1)*n)**2-1280**2*((i+1)**2+(j+1)**2))//(2*(i+1)*(j+1)*1280**2))
            if lo==0 or lo<=S<=hi or hi>=2*S:
                continue
            t=9*S*S-max(abs(lo-2*u_b),abs(hi-2*l_b))**2
            if t<=0:
                continue
            a=(t*t//S**2)*R//(18*S*(hi+u_b))
            if hi<S:
                v=h[lo]+(314159**2*R//100000**2)*lo*lo//S**2
            else:
                v=h[hi]
            b=v*lo**2//(4*S**2)
            total+=a*b//z
        assert total==fast(i,j,n)
        return total
    for case in [(2,2),(2,3),(3,3)]:
        test.prove(audit,case)

def direct(f,m):
    # Evaluate point response from the original u,v formula, independent of x.
    def value(p,q):
        s=f/20
        u,v=p/s,q/s
        z=u*u+v*v-3
        t=(4*v*v-(1+v*v-u*u)**2)/(4*u*v)
        ell=np.log(np.abs((3-(u+v)**2)/(3-(u-v)**2)))
        energy=(u*v/12)*t**2*(3*z/(4*u**3*v**3))**2*((-4*u*v+z*ell)**2+(np.pi*z)**2*(u+v>np.sqrt(3)))
        return float(np.sum(energy*m/(32*f)*((s<=p+q)&(s>=abs(p-q)))))
    for p,q in [(1,2),(1,1.945),(1,1.90),(1.4,1.5)]:
        a,b,d=value(p,p),value(p,q),value(q,q)
        print("p, q, diagonal, cross, diagonal, equal mix:",p,q,a,b,d,(a+d+2*b)/4)
        assert min(a,d)>=.22 and b>=.12
    # Test the original paper's endpoint mixture.
    w=.48545025121841786
    print("Original optimizing distribution, centres:",w*w*value(1,1)+2*w*(1-w)*value(1,2)+(1-w)**2*value(2,2))
    print("Point samples are illustrative only.")

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O")
    arg=argparse.ArgumentParser()
    arg.add_argument('--extract')
    f,c,s,m=test.read_bins(arg.parse_args().extract)
    check(f,m)
    direct(f,m)
