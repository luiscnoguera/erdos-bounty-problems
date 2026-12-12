"""Rational checks of heavy face switching and finite grid diagnostics."""
from fractions import Fraction as Q
from itertools import product
from math import gcd


def branch_tests():
    eps=Q(1,8)
    tau=Q(1,5)
    counts=[0,0]
    for cap in product(range(1,8),repeat=3):
        for a in product(*(range(c+1) for c in cap)):
            if not sum(a):
                continue
            P=[Q(n,sum(cap)) for n in cap]
            Qs=[Q(n,sum(a)) for n in a]
            p=P[0]+P[1]
            q=Qs[0]+Qs[1]
            if p<tau:
                continue
            if q<=(1-eps)*p:
                assert Qs[2]/P[2]>=1+eps*tau
                assert Qs[2]>=eps*tau
                counts[0]+=1
            else:
                good=[i for i in range(2) if Qs[i]>=(1-2*eps)*P[i]]
                assert max(Qs[i] for i in good)>=eps*tau/2
                counts[1]+=1
    for j in range(1,101):
        assert 1- Q(1,8*j*j)>0
    product_retained=Q(1)
    for j in range(1,101):
        product_retained*=1-Q(1,8*j*j)
    assert product_retained>=Q(3,4)
    print(f"Exact switch: {counts[0]} depleted-band cases, {counts[1]} compression cases")


def phase(n,x,f):
    return Q((x*f)%n,n)


def grid_tests():
    checked=0
    for n,i,others,a,b,t in product(
        (45,60,63,77,96,121),(1,2,3,6,10),((),(3,),(4,9),(6,10)),
        (Q(0),Q(1,13)), (Q(2,5),Q(4,5)), (Q(1,50),Q(1,16))):
        H={x for x in range(n) if all(x*j % n==0 for j in others)}
        m=len({phase(n,x,i) for x in H})
        if m*(b-a)<=1:
            continue
        K={x for x in range(n) if a<=phase(n,x,i)<=b
           and all(phase(n,x,j)<=Q(2,5) for j in others)}
        if not K:
            continue
        W={x for x in K if min(phase(n,x,i)-a,b-phase(n,x,i))<=t}
        assert Q(len(W),len(K))<=(2*m*t+2)/(m*(b-a)-1)
        checked+=1
    print(f"Free-grid bound: {checked} finite configurations")


def tight_ranges():
    checked=0
    for M,L,b in ((5,101,12),(7,201,15),(9,1001,34),(11,4001,77)):
        N=M*L
        K={x for x in range(L+b+1) if phase(N,x,M)<=Q(b,L)}
        assert K==set(range(b+1))|set(range(L,L+b+1))
        assert len({phase(N,x,1) for x in K})==2*(b+1)
        assert all(min(x,L+b-x)<=b for x in K)
        D={0,1,4,5}
        A=D|{L+x for x in D}
        assert not any(x!=z and (2*y-x-z)%N==0 for x,y,z in product(A,repeat=3))
        assert Q(len(D),b+1)==Q(len(A),len(K))
        checked+=1
    print(f"Tight two-cluster examples: {checked} cyclic instances")


if __name__=="__main__":
    branch_tests()
    grid_tests()
    tight_ranges()
