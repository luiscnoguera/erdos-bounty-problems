"""Exact finite checks with numerical complex witnesses/spectral tests."""
from fractions import Fraction as Q
from itertools import product
from cmath import exp
from math import floor, pi, sin


def unit(n, f, x):
    return exp(2j*pi*((f*x)%n)/n)


def run_cases():
    count=0
    for n,length,r in product((1009,1409,1901,2503),(120,200,268),(1,2)):
        K={i+300*j for i in range(length) for j in range(r)}
        A={x for x in (0,1,4,5,16,17,20,21) if x in K}
        for f in (1,2,3,5,7):
            signal=abs(sum(unit(n,f,x) for x in A)/len(A)-sum(unit(n,f,x) for x in K)/len(K))
            delta=Q(max(0,floor(10000*signal)-1),10000)
            L=floor(delta*len(K)/(32*r))
            if L<1 or Q(min(f,n-f),n)>Q(1,12*L):
                continue
            B={i%n for i in range(-L,L+1)}
            Kp={(x+b)%n for x in K for b in range(-2*L,2*L+1)}
            assert len(Kp-K)<=4*L*r and Q(len(Kp-K),len(K))<=delta/8
            best=max(Q(len({(z+b)%n for b in B}&A),len(B))
                     for z in Kp if {(z+b)%n for b in B}<=Kp)
            assert best>=Q(len(A),len(K))*(1+delta/10)
            assert len(B)>=delta*len(K)/(32*r)
            count+=1
    print(f"Run-padding density and retention: {count} tested cases")


def triad(f,n):
    inv=pow(2,-1,n)
    return sum(f[x]*f[(x+y)*inv%n]*f[y] for x in range(n) for y in range(n))/(n*n)


def quotient_cases():
    c=0
    for n,q,seed in product((15,21,35),(3,5,7),range(12)):
        if n%q:
            continue
        A={x for x in range(n) if (x*x+seed*x+3*seed)%11<3}
        if not A:
            continue
        indicator=[Q(x in A) for x in range(n)]
        coarse=[sum(indicator[y] for y in range(x%q,n,q))/(n//q) for x in range(n)]
        rest=[a-b for a,b in zip(indicator,coarse)]
        assert triad(indicator,n)==triad(coarse,n)+triad(rest,n)
        for f in (1,2,3):
            m=len({(f*x)%n for x in range(0,n,q)})
            if m<=1:
                continue
            z=sum(rest[x]*unit(n,f,x) for x in range(n))/n
            peak=Q(0)
            for a in range(n//m):
                shift=Q(2*a+1,2*n)
                rows=[[] for _ in range(m)]
                for x in range(n):
                    angle=(Q(f*x,n)-shift)%1
                    rows[floor(angle*m)].append(x)
                for row in rows:
                    assert len(row)==n//m
                    assert all(sum(x%q==u for x in row)==n//(q*m) for u in range(q))
                    peak=max(peak,sum(rest[x] for x in row)/len(row))
            assert float(peak)+1e-12>=sin(pi/m)/(2*pi/m)*abs(z)
        c+=1
    print(f"Exact quotient triad identities and finite sector checks: {c}")


def parity_cases():
    checks=0
    for n0,n1,keep0,keep1 in product(range(1,8),repeat=4):
        if keep0>n0 or keep1>n1:
            continue
        p=Q(keep0+keep1,n0+n1)
        eta=min(Q(keep0,n0),Q(keep1,n1))/p
        for split0,split1 in product(range(keep0//2+1),range(keep1//2+1)):
            eps=max(Q(split0,keep0),Q(split1,keep1))
            kappa=Q((n0+n1)**2,n0*n0+n1*n1)
            kp=Q((keep0+keep1)**2,split0**2+(keep0-split0)**2+split1**2+(keep1-split1)**2)
            assert kp*eta**2*(1-2*eps)<=kappa
            checks+=1
    print(f"Exact parity-class costs: {checks}")


if __name__=="__main__":
    run_cases()
    quotient_cases()
    parity_cases()
