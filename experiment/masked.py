"""Exploratory test for an ideal response with the published O4a HL mask.

Usage: python masked.py [--extract o4a_extract.txt]
Without --extract, fetch LVK table from the cited public release in memory.
No strain data, calibration inference or official LVK likelihood is used here.
"""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

import argparse
import hashlib
from pathlib import Path
from statistics import NormalDist
from urllib.request import urlopen
import numpy as np

URL = 'https://dcc.ligo.org/public/0204/G2502630/001/C_O4a_HL.txt'
S, R = 4096, 10**6
N = 839
MAX_DEPTH = 10

def read_bins(path):
    if path:
        raw = Path(path).read_bytes()
    else:
        with urlopen(URL,timeout=60) as response:
            raw = response.read()
    rows = np.loadtxt([r for r in raw.splitlines() if r.strip() and not r.startswith(b"#")][:N])
    assert rows.shape == (N,4)
    f,c,s,m = rows.T
    assert np.array_equal(f,20+np.arange(N)/32)
    assert (f[-1] < 80/3**.5 < f[-1]+1/32)
    assert np.all((m==0) | (m==1)) and sum(m)==783 and np.all(s>0)
    digest=hashlib.sha256(rows.astype('<f8').tobytes()).hexdigest()
    print("SHA256 of 839 rows as little-endian float64",digest)
    assert digest=="f762903ae527094227e234748bfcb4b9822712383132e13b487f60eb28d6e935"
    return f,c,s,m

def h2_floor(k):
    # Lower bound R * max(0,-H(k/S))**2. Reduce the logarithm by powers of 2.
    if k==S or k>=2*S:
        return 0
    prec=10**14
    def loglo(a,b):
        # Floor each positive term of 2*atanh((a-b)/(a+b)).
        t,u=a-b,a+b
        return sum((2*prec*t**j)//(j*u**j) for j in range(1,26,2))
    a,b=S+k,abs(S-k)
    n=0
    while a>2*b:
        b*=2
        n+=1
    v=max(0,k*(n*loglo(2,1)+loglo(a,b))-2*S*prec)
    return R*v*v//(S*prec)**2

def make_lower(bins):
    # bins store 32 times the central frequency in Hz, all between 640 and 1478.
    # All arrays used in the comparison are signed 64 bit integers.
    bins=np.array(bins,dtype=np.int64)
    assert np.min(bins)>=640 and np.max(bins)<=1478 and len(bins)<=839
    down,up = 3*(2*bins-1)**2,3*(2*bins+1)**2
    h2 = np.array([h2_floor(k) for k in range(2*S+1)],dtype=np.int64)
    assert np.max(h2)<60*R
    # floor of R*pi_lower**2
    pi2=314159**2*R//100000**2
    def lower(i,j,n):
        # Rectangle [i/n,(i+1)/n] x [j/n,(j+1)/n], i<=j.
        # The positive part of x decreases in p,q. Discard x<=0.
        assert n<=1024 and n<=i<=j<2*n
        l = np.maximum(0,(down*n*n-((i+1)**2+(j+1)**2)*1280**2)*S//(2*(i+1)*(j+1)*1280**2))
        u = np.maximum(0,-(( (i*i+j*j)*1280**2-up*n*n)*S//(2*i*j*1280**2)))
        blo=S if i==j else S*((i+1)**2+j*j)//(2*(i+1)*j)
        bhi=-(-S*(i*i+(j+1)**2)//(2*i*(j+1)))
        # G^2*2(x+b) = [9-(x-2b)^2]_+^2 / (18*(x+b)). The positive part
        # enforces the triangle condition. Discard extra precision downwards.
        num=np.maximum(0,9*S*S-np.maximum((l-2*bhi)**2,(u-2*blo)**2))
        angular=(num*num//(S*S))*R//(18*S*(u+bhi))
        # H is decreasing left of 1 and increasing to the right for positive x.
        # For a bin spanning the resonance take zero. Drop H for u>=2 on the right.
        hmin=np.where(u<S,h2[np.minimum(l,S)],np.where(l>S,h2[np.minimum(u,2*S)],0))
        wmin=l*l*(hmin+np.where(u<S,pi2*l*l//(S*S),0))//(4*S*S)
        return int(np.sum((angular*wmin)//bins))
    return lower

def prove(lower,case):
    # The boundary p=1.5 may be assigned to either side. Cover both.
    i,j = case
    threshold = 220 if i==j else 120
    stack=[(i,j,2)]
    count,area,maxn=0,0,1
    target=threshold*R**2//1000
    lowest=R**2
    while stack:
        i,j,n=stack.pop()
        if i>j:
            continue
        v=lower(i,j,n)
        if v>=target:
            area+=(1+(i!=j))*(2**MAX_DEPTH//n)**2
            count+=1
            maxn=max(maxn,n)
            lowest=min(lowest,v)
        elif n<2**MAX_DEPTH:
            stack.extend((2*i+a,2*j+b,n*2) for a in range(2) for b in range(2))
        else:
            raise ArithmeticError(("Unresolved rectangle",i,j,n,v))
    assert area==4**(MAX_DEPTH-1)*(1+(case[0]!=case[1]))
    print("Block, threshold, rectangles, finest denominator, minimum lower sum:",
          case,threshold/1000,count,maxn,lowest/R**2)
    return area

def statistics(f,c,s,m):
    h = .679
    redshift = 1.62e-5
    k = .17
    w = m/(32*f)
    y = float(np.dot(w,c))
    sd = float(np.linalg.norm(w*s))
    z = NormalDist().inv_cdf(.95)
    def to_A(limit,coef=k):
        return (limit*h*h/(redshift*coef))**.5
    print("N, kept, first and last centres, weight sum:",len(f),int(sum(m)),f[0],f[-1],sum(w))
    print("Weighted estimate, diagonal sigma, ratio:",y,sd,y/sd)
    u = max(0,y)+z*sd
    print("Clipped one-sided Gaussian illustration (Y, A):",u,to_A(u))
    print("Unclipped Gaussian illustration (Y, A):",y+z*sd,to_A(max(0,y+z*sd)))
    # Sensitivity to an illustrative calibration change and to neighbouring correlations.
    print("A if gain=0.919:",to_A(u/.919))
    for rho in (-.15,.15):
        sd2=(sd**2+2*rho*np.dot((w*s)[1:],(w*s)[:-1]))**.5
        print("rho, sigma, clipped A:",rho,sd2,to_A(max(0,y)+z*sd2))
    print("CMB/BBN using LVK reference, then Goldstein-Hill:")
    for energy in [1.3e-6,5.6e-6*.107]:
        print("h^2 Omega total, full-band A:",energy,(energy/(redshift*.3157))**.5)
    print("CMB/BBN lower signal for A=0.01:",redshift*.3157*.01**2)
    print("A in centred octave for unit-width lognormal with total amplitude 0.05:")
    import math
    print(.05*math.erf(math.log(2)/(2*math.sqrt(2))))
    print("Input scale (1/Mpc), from f=c*k/(2*pi) today:",20*2*math.pi*3.085677581491367e22/299792458)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so integrity checks are enabled")
    arg=argparse.ArgumentParser()
    arg.add_argument('--extract',help="local public data file or its first 839 rows")
    opt=arg.parse_args()
    f,c,s,m=read_bins(opt.extract)
    lower=make_lower(np.flatnonzero(m)+640)
    assert sum(prove(lower,b) for b in [(2,2),(2,3),(3,3)])==4**MAX_DEPTH
    statistics(f,c,s,m)
