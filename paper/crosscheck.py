"""Non-rigorous cross-check in the original frequency variable. Run in Python 3.
Only mpmath is required. This file does not import certificate.py.
"""

__author__ = "Sergio Martín"
__version__ = "0.1.0"
__credits__ = "Project author and coordinator: Sergio Martín. Research and code generated with OpenAI ChatGPT."

import mpmath as m

def original(k, p, q):
    # Kohri & Terada, Eqs. (6), (14), (26). Unit masses in log momenta.
    # Split the logarithm at the resonance so no endpoint is sampled directly.
    u, v = p/k, q/k
    z = u**2+v**2-3
    P = (4*v**2-(1+v**2-u**2)**2)/(4*u*v)
    res = (p+q)/m.sqrt(3)
    num = 3*abs(k-res)*(k+res)
    if num == 0:
        return m.mpf(0)  # value on a set of integration measure zero
    ell = m.log(num/(3*k*k-(p-q)**2))
    t = (-4*u*v+z*ell)**2
    if k < res:
        t += (m.pi*z)**2
    return (u*v/12)*P**2*(3*z/(4*u**3*v**3))**2*t/k


def pair(p,q):
    p,q = m.mpf(p), m.mpf(q)
    lo, hi = max(1,abs(p-q)), min(4/m.sqrt(3),p+q)
    res = (p+q)/m.sqrt(3)
    cuts = [lo,res,hi] if lo < res < hi else [lo,hi]
    return m.quad(lambda k: original(k,p,q), cuts)


def transformed(p,q):
    p,q = m.mpf(p), m.mpf(q)
    b = (p*p+q*q)/(2*p*q)
    lo, hi = max(2*b-3,3/(2*p*q)-b), min(2*b+3,8/(p*q)-b)
    def f(x):
        if x == 1:
            return m.mpf(0)
        g = (9-(x-2*b)**2)/(6*(x+b))
        h = 2+x*m.log(abs((1-x)/(1+x)))
        return (g*x/2)**2*(h**2+(m.pi*x)**2*(x<1))
    return m.quad(f,[lo,1,hi] if hi > 1 else [lo,hi])


def main():
    m.mp.dps = 52
    vals = []
    for p,q in [(1,1),(1,2),(2,2),('1.5','1.5'),('1.13','1.90'),('1.98','1.994'),('1.01','1.24')]:
        v = pair(p,q)
        error = abs(v-transformed(p,q))
        if error > m.mpf("1e-40"):
            raise ArithmeticError((p,q,error))
        vals.append(v)
        print(f"K({p},{q}) = {m.nstr(v,24)}   |difference| = {m.nstr(error,4)}")
    a,h,d = vals[:3]
    D = a+d-2*h
    w = (d-h)/D
    c = (a*d-h*h)/D
    for name,value in [('w',w),('1-w',1-w),('C',c),('D',D),
                       ('reduction relative to weaker endpoint signal',1-c/d)]:
        print(name, m.nstr(value,26))


if __name__ == "__main__":
    main()
