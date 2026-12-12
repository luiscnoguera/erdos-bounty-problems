"""Finite verification of window geometry and representative entropy gains."""
from cmath import exp
from fractions import Fraction as Q
from itertools import product
from math import log, pi, prod


def norm(n,f,x):
    y=(f*x)%n
    return Q(min(y,n-y),n)


def box(n, rules):
    return {x for x in range(n) if all(norm(n,f,x)<=r for f,r in rules)}


def test_geometry():
    total=0
    for n, old, fresh, s in product(
        (31,36,47,63,71), ((),(1,),(2,5),(3,3)), ((),(1,),(1,2),(5,9,2)),
        (Q(1,12),Q(1,5),Q(1,4))):
        widths=[Q(1,5),Q(1,4)]
        K=box(n,list(zip(old,widths)))
        inner=box(n,[(f,(1-s)*r) for f,r in zip(old,widths)])
        outer=box(n,[(f,(1+s)*r) for f,r in zip(old,widths)])
        B=box(n,[(f,s*r/2) for f,r in zip(old,widths)]+[(f,Q(1,24)) for f in fresh])
        assert Q(len(B),len(K))>=(s/5)**len(old)*Q(1,25)**len(fresh)
        assert all((x+b)%n in K for x,b in product(inner,B))
        assert all((x+b)%n in outer for x,b in product(K,B))
        for lam in fresh:
            assert abs(sum(exp(2j*pi*lam*b/n) for b in B)/len(B))>=.5
        if n%2:
            Kshift={(x+7)%n for x in K}
            count=sum((x+z)*pow(2,-1,n)%n in Kshift for x,z in product(Kshift,repeat=2))
            assert count*(2**len(old))>=len(Kshift)**2
        total+=1
    print(f"Window geometry and mass: {total} configurations")


def gains():
    total=0
    for p, m, use_subgroup in product((31,53,73,101), (3,5), (False,True)):
        n=p*m if use_subgroup else p
        K=set(range(0,n,m if use_subgroup else 1))
        old=[(p,Q(1,10*m))] if use_subgroup else []
        B=box(n,[(f,r/10) for f,r in old]+[(1,Q(1,16)),(2,Q(1,16))])
        A={x for x in K if x<n//8}
        alpha=Q(len(A),len(K))
        d=min(abs(sum(exp(2j*pi*f*x/n) for x in A)/len(A)-
                  sum(exp(2j*pi*f*x/n) for x in K)/len(K)) for f in (1,2))
        rows=[Q(len({(z+b)%n for b in B}&A),len(B)) for z in K]
        D=sum(float(b)*log(b/alpha) for b in rows if b)/(len(A))
        assert D>=2*d*d/64-1e-12
        assert max(rows)>=alpha*exp(2*d*d/128).real
        assert max(rows)>=alpha*(1+d/8)
        total+=1
    print(f"Exact windows and numerical entropy transfer: {total} finite subgroup or full-group cases")


def thin_example():
    n=10007
    p=100
    A={sum((4**i)*((b>>i)&1) for i in range(3)) for b in range(8)}
    thin=set(range(p))
    assert A<=thin
    B=box(n,[(1,Q(1,16)),(2,Q(1,16))])
    assert len(B)>5*len(thin)
    assert A<=B
    assert Q(len(A),len(B))>Q(len(A),n)
    # The actual fixed shifted phase-cell example.
    eps=Q(2*p-1,n)
    assert eps<Q(1,32)
    assert {x for x in range(n) if Q(x,n)<Q(1,32) and Q(2*x,n)<eps}==thin
    print(f"Thin cell comparison: {len(thin)} points vs symmetric window {len(B)} points")


if __name__=="__main__":
    test_geometry()
    gains()
    thin_example()
