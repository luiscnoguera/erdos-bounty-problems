"""Finite numerical checks; analytical proofs are in RelativeSpectrum.md."""
from cmath import exp
from fractions import Fraction
from itertools import product
from math import ceil, cos, floor, fsum, pi, sin

def dist(x):
    return abs(x-round(x))

def freqs(n, basis, degrees):
    out = {0}
    for b,m in zip(basis,degrees):
        out = {(x+k*b)%n for x in out for k in range(1-m,m)}
    return out

def fejer(m,u):
    if dist(u)<1e-14:
        return 1.0
    return (sin(pi*m*u)/(m*sin(pi*u)))**2

def variants():
    for n in (23,24,47,48,67,127):
        for basis in ((1,), (2,), (0,3), (2,2), (2,4), (1,7,13), (2,2,4)):
            for shift in (0,3):
                yield n,basis,shift,tuple((0.13,0.20,0.16)[:len(basis)])

def test_basic():
    count, dissociated = 0, 0
    for n,basis,shift,r in variants():
        d=len(basis)
        m=[floor(1/(2*s)) for s in r]
        phase=[[(a*(x-shift)%n)/n for a in basis] for x in range(n)]
        k=[x for x in range(n) if all(dist(u)<=s+1e-14 for u,s in zip(phase[x],r))]
        h=[1.0 for _ in range(n)]
        for x in range(n):
            for a,u in zip(m,phase[x]):
                h[x] *= 3*fejer(a,u)
        assert min(h[x] for x in k)>=1-1e-10
        assert fsum(h)<=30**d*len(k)+1e-9
        sig=freqs(n,basis,m)
        total=fsum(h)
        for f in set(range(n))-sig:
            assert abs(sum(h[x]*exp(2j*pi*f*x/n) for x in range(n))) < 1e-9*total
        selected=[]
        for f in range(n):
            if f in selected:
                continue
            proposed=selected+[f]
            if all(sum(e*y for e,y in zip(w,proposed))%n not in sig
                   for w in product((-1,0,1),repeat=len(proposed)) if any(w)):
                selected=proposed
        span=freqs(n,selected,[2]*len(selected))
        assert {(s+y)%n for s in sig for y in span} == set(range(n))
        assert abs(fsum(h[x]*float_product(1+.3*cos(2*pi*f*x/n) for f in selected)
                        for x in range(n))/total-1) < 1e-10
        count+=1
        dissociated+=bool(selected)
    print(f"Basic majorant and support: {count} cases ({dissociated} nonempty relative bases)")

def float_product(values):
    out=1.0
    for v in values:
        out*=v
    return out

def test_enlarged():
    count=0
    for n,basis,shift,r in list(variants())[::6]:
        d=len(basis)
        tau=.25
        m=[512]*d
        eta=max(1/(a*tau*s) for a,s in zip(m,r))
        radii=[(1+tau/2)*s for s in r]
        values=[]
        for a,b in zip(m,radii):
            c=[2*(1-k/a)*sin(2*pi*k*b)/(pi*k) for k in range(1,a)]
            values.append([2*b+fsum(t*cos(2*pi*k*j/n) for k,t in enumerate(c,1)) for j in range(n)])
        h=[]
        k=[]
        larger=[]
        for x in range(n):
            idx=[a*(x-shift)%n for a in basis]
            h.append(float_product(values[i][j]/(1-eta) for i,j in enumerate(idx)))
            if all(dist(j/n)<=s+1e-14 for j,s in zip(idx,r)):
                k.append(x)
            if all(dist(j/n)<=(1+tau)*s+1e-14 for j,s in zip(idx,r)):
                larger.append(x)
        assert min(h[x] for x in k) >= 1-1e-10
        assert fsum(h) <= (len(larger)+len(k)*7*d*eta*10**(d-1))/(1-eta)**d+1e-8
        count+=1
    for d in range(1,21):
        for den in (1,2,8,128):
            eps=Fraction(1,den)
            eta=eps/(64*d*10**d)
            assert (1+eps+7*d*eta*10**(d-1))/(1-eta)**d <= 1+4*eps
    print(f"Convolved majorant: {count} finite cases; 80 exact mass-budget checks")

if __name__=="__main__":
    test_basic()
    test_enlarged()
