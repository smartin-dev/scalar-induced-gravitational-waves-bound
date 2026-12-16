"""Finite rational checks for the octave theorem. Python >= 3.10, standard library.
Run: python certificate.py   (optionally --csv boxes.csv to save the partition).
All proof decisions use integers or fractions. Decimal displays are informational.
The mathematical reduction, including corner derivatives, is in the manuscript.
"""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from functools import lru_cache
import argparse
import csv

M, LEVELS = 1024, 26
S = M * 2**LEVELS
D, LOG, TERMS = 10**18, 10**24, 14
PILO, PIHI = Q(314159,100000)**2, Q(314160,100000)**2
EPS = Q(1,64)
ONE, TWO = Q(1), Q(2)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def log_unit(n, d):
    """Integer enclosure of LOG * log(n/d) on [1,2]."""
    require(d <= n <= 2*d and d > 0, "range reduction")
    a,b = n-d,n+d
    u,v = a,b
    lo = 0
    for j in range(TERMS):
        lo += 2*LOG*u // ((2*j+1)*v)
        u *= a*a
        v *= b*b
    # h=(n-d)/(n+d) <= 1/3, hence 1/(1-h*h) <= 9/8.
    rem = 18*LOG*u // (8*(2*TERMS+1)*v) + 1
    return lo, lo + TERMS + rem


LN2 = log_unit(2,1)


@lru_cache(8)
def h_bounds(t):
    """Bounds for H(t/S). H is even."""
    r = abs(t)
    require(r != S, "resonance is handled separately")
    n,d = S+r, abs(S-r)
    m = 0
    while n > 2*d:
        m += 1
        d *= 2
    low,high = log_unit(n,d)
    return 2-Q(r*(high+m*LN2[1]), S*LOG), 2-Q(r*(low+m*LN2[0]), S*LOG)


def grid():
    nodes = {S}
    for j in range(LEVELS+3):
        for i in range(M+1):
            delta = (M+i) * 2**j
            if S-delta >= -5*S//8:
                nodes.add(S-delta)
            if S+delta <= 11*S//2:
                nodes.add(S+delta)
    mesh = sorted(nodes)
    require(mesh[0] == -5*S//8 and mesh[-1] == 11*S//2 and 0 in nodes, "mesh")
    return mesh


X = grid()


def cell_weights(l,r):
    """Lower and upper integer bounds on D times the integral of W."""
    require(not (l < 0 < r or l < S < r), "monotonicity")
    left = Q(r**3-l**3,12*S**3)
    right = Q(r**5-l**5,20*S**5) if r <= S else 0
    if l == S or r == S:
        require(r-l == M, "tail length")
        lower_abs = max(0,-h_bounds(r if l == S else l)[1])
        # Average of log(eps/t) on (0,eps) is 1, second moment is 2.
        a = 2+2*Q((LEVELS+2)*LN2[1],LOG)
        high = (a*a+4*a+8+4*PIHI) / 2**LEVELS
    else:
        u,v = h_bounds(l),h_bounds(r)
        lower_abs = max(0,min(u[0],v[0]),-max(u[1],v[1]))
        upper_abs = max(abs(h) for h in (*u,*v))
        high = upper_abs**2*left+PIHI*right
    low = lower_abs**2*left+PILO*right
    require(0 <= low <= high, "weight enclosure")
    return int(D*low), int(D*high)+1


def g_floor(t,b):
    """Truncate D*G toward zero, only in the nonnegative triangle."""
    m,n = b.numerator,b.denominator
    num = 9*(S*n)**2-(t*n-2*m*S)**2
    den = 6*S*n*(t*n+m*S)
    require(num >= 0 and den > 0, "angular domain")
    return (D*num)//den


@lru_cache(24)
def g_values(b):
    start = bisect_left(X,(2*b-3)*S)
    stop = bisect_right(X,(2*b+3)*S)
    v = [None]*len(X)
    for i in range(start,stop):
        v[i] = g_floor(X[i],b)
    return v


def box_interval(p,u,q,v):
    """p<=p'<=u and q<=q'<=v. Use the common interval of admissible x."""
    rmax = max(u/q, v/p)
    rmin = max(ONE, p/v, q/u)
    bmax,bmin = (rmax+1/rmax)/2,(rmin+1/rmin)/2
    lo = max((3-p*p-q*q)/(2*p*q), 2*bmax-3)
    hi = min((16-u*u-v*v)/(2*u*v), 2*bmin+3)
    first,last = bisect_left(X,S*lo),bisect_right(X,S*hi)-1
    require(0 <= first < last < len(X), "empty x interval")
    return bmin,bmax,first,last


def lower(box,weights):
    bmin,bmax,first,last = box_interval(*box)
    ga,gb = g_values(bmin),g_values(bmax)
    total = 0
    for i in range(first,last):
        g = min(gb[i],gb[i+1])
        if X[i] >= S:
            g = min(g,ga[i],ga[i+1])
        total += g*g*weights[i][0]
    return Q(total,D**3)


def corner_upper(p,q,weights):
    """For b=1 G decreases, for b=5/4 its maximum is at the node x=1."""
    b,_,i,j = box_interval(p,p,q,q)
    require(b in (ONE,Q(5,4)), "unexpected corner")
    require(X[i] == max((3-p*p-q*q)/(2*p*q),2*b-3)*S and
            X[j] == min((16-p*p-q*q)/(2*p*q),2*b+3)*S, "endpoint mismatch")
    g = g_values(b)
    return Q(sum((1+max(g[t],g[t+1]))**2*weights[t][1] for t in range(i,j)),D**3)


def derivative_integrals(weights):
    """Enclose the two auxiliary integrals used in the corner proof."""
    top = bot = 0
    g = g_values(Q(5,4))
    for i,(l,r) in enumerate(zip(X,X[1:])):
        sup = Q(2,3) + max(0,Q(3*(S-l),2*(S+l)))
        top += 2*(int(D*sup)+1)*weights[i][1]
        if S//2 <= l < r <= 3*S//2:
            b = Q(5,4) if r <= S else Q(123,100)
            y = Q(r,S)
            m = Q(2,3) + Q(3,2)*(1-y*y)/(y+b)**2
            require(m >= 0,"wrong sign for -G_b")
            bot += 2*min(g[i],g[i+1])*int(D*m)*weights[i][0]
    top,bot = Q(top,D**2), Q(bot,D**3)
    require(top < Q(2459,1000) and bot > Q(605,1000), "derivative integral test")
    print("Upper bound for |J| and lower bound for -J in mixed corners:")
    print(float(top),float(bot))


def interp(p,q,c):
    a,h,d = c
    return (2-p)*(2-q)*a + ((2-p)*(q-1)+(p-1)*(2-q))*h + (p-1)*(q-1)*d


def inside_corner(p,u,q,v):
    return (u <= 1+EPS or p >= 2-EPS) and (v <= 1+EPS or q >= 2-EPS)


def cover(weights,c,path):
    queue = [(ONE,TWO,ONE,TWO,0)]
    rows = []
    min_gap = ONE
    covered = 0
    while queue:
        p,u,q,v,depth = queue.pop()
        if p >= v:  # mirror of a box across the diagonal
            continue
        if inside_corner(p,u,q,v):
            rows.append((p,u,q,v,depth,"derivative",""))
        else:
            lo = lower((p,u,q,v),weights)
            hi = max(interp(s,t,c) for s in (p,u) for t in (q,v))
            if lo <= hi:
                require(depth < 16,"unresolved box")
                m,n = (p+u)/2,(q+v)/2
                for a,b in [(p,m),(m,u)]:
                    for e,f in [(q,n),(n,v)]:
                        queue.append((a,b,e,f,depth+1))
                continue
            min_gap = min(min_gap,lo-hi)
            rows.append((p,u,q,v,depth,"strict",lo-hi))
        covered += (u-p)*(v-q)*(1 if p==q else 2)
    require(covered == 1,"incomplete cover")
    require(min_gap > Q(8,100000),"margin in paper")
    require(len(rows) == 89 and sum(r[5]=="strict" for r in rows) == 86
            and max(r[4] for r in rows) == 9, "partition in paper")
    print("Upper triangle incl. diagonal, strict boxes, corner boxes, maximum depth:")
    print(len(rows),sum(r[5]=="strict" for r in rows),sum(r[5]=="derivative" for r in rows),max(r[4] for r in rows))
    print("Smallest strict box margin:",float(min_gap))
    if path:
        with open(path,"w",newline="",encoding="ascii") as f:
            w = csv.writer(f,lineterminator="\n")
            w.writerow(["p_low","p_high","q_low","q_high","depth","method","gap_lower"])
            w.writerows(rows)


def single_line(weights,d_upper):
    # At p=q the entire angular table is independent of p (b=1).
    # All p in [1,127/64] are covered. Monotonicity treats the last 1/64.
    g = g_values(ONE)
    total = [0]
    for i,(l,r) in enumerate(weights):
        t = 0 if X[i+1] > 5*S else min(g[i],g[i+1])**2*l
        total.append(total[-1]+t)
    m = ONE
    for j in range(64,127):
        p,u = Q(j,64),Q(j+1,64)
        first = bisect_left(X,S*(Q(3,2)/p**2-1))
        last = bisect_right(X,S*min(5,8/u**2-1))-1
        m = min(m,Q(total[last]-total[first],D**3))
    print("Lower bound on diagonal for 1 <= p <= 127/64:",float(m))
    require(m > max(d_upper,Q(405,1000)),"monochromatic bound")


def main(path):
    weights = [cell_weights(l,r) for l,r in zip(X,X[1:])]
    print("Number of x cells:",len(weights))
    derivative_integrals(weights)
    corners = [(ONE,ONE),(ONE,TWO),(TWO,TWO)]
    lo = [lower((p,p,q,q),weights) for p,q in corners]
    hi = [corner_upper(p,q,weights) for p,q in corners]
    print("Enclosures of a,h,d, decimal output only:")
    for a,b in zip(lo,hi):
        print(float(a),float(b))
    require(all(Q(l,1000)<a<=b<Q(u,1000) for l,u,a,b in
                zip((405,230,395),(407,232,397),lo,hi)),"corner enclosures")
    def optimum(c):
        a,h,d = c
        return (a*d-h*h)/(a+d-2*h)
    require(Q(3157,10000) < optimum(lo) <= optimum(hi) < Q(3159,10000),"optimum")
    print("Enclosure of minimum (conditional on analytical proof):")
    print(float(optimum(lo)),float(optimum(hi)))
    require(all(Q(l,100000) < a <= b < Q(u,100000) for l,u,a,b in
                zip((40597,23058,39602),(40618,23071,39628),lo,hi)),"table")
    single_line(weights,hi[2])
    cover(weights,hi,path)
    print("All rational checks passed.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv",help="write the exact cover of the upper triangle")
    main(ap.parse_args().csv)
