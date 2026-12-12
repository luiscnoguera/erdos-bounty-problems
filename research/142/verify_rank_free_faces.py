"""Numerical spectral checks with exact arithmetic for cell mass budgets."""
from collections import Counter
from cmath import exp
from fractions import Fraction as Q
from math import ceil, cos, floor, pi, sin


def angles(n,eta,x):
    v=eta*x % n
    return Q(v-n if 2*v>n else v,n)


def choose(K,A,n,eta,j,lower):
    K=set(K)
    A=set(A)&K
    coords={x:angles(n,eta,x) for x in K}
    low,high=min(coords.values()),max(coords.values())
    length=high-low
    assert length>0
    R=max(1,ceil(4*pi*abs(j)*length/lower))
    cells={x:min(R-1,int(R*(coords[x]-low)/length)) for x in K}
    ps,qs=Counter(cells.values()),Counter(cells[x] for x in A)
    eligible=[y for y in qs if Q(qs[y],len(A))>=(1+lower/8)*Q(ps[y],len(K))]
    assert sum(Q(qs[y],len(A)) for y in eligible)>=lower/8
    chosen=max(eligible,key=qs.get)
    assert Q(qs[chosen],len(A))>=lower/(8*R)
    return {x for x,y in cells.items() if y==chosen}


def amplitude(n,K,A,f):
    chi=lambda x: exp(2j*pi*(x*f % n)/n)
    return abs(sum(map(chi,A))/len(A)-sum(map(chi,K))/len(K))


def test_exhaustive():
    checked=0
    for n in (9,11):
        K={x for x in range(n) if abs(angles(n,1,x))<=Q(3,8)}
        for mask in range(1,1<<n):
            A={x for x in K if mask>>x&1}
            if not A or A==K:
                continue
            for f in (1,2,3):
                amp=amplitude(n,K,A,f)
                lower=Q(max(0,floor(100000*amp)-1),100000)
                if not lower:
                    continue
                child=choose(K,A,n,1,f,lower)
                assert Q(len(A&child),len(child)) >= Q(len(A),len(K))*(1+lower/8)
                checked+=1
    print(f"One-axis gain and mass certificates: {checked} finite spectral cases")


def circle(u):
    return abs(u-round(u))


def test_boundary():
    n,r,h,t=60013,Q(1,4),Q(1,1800),Q(1,75)
    K={x for x in range(n) if abs(angles(n,1,x))<=r}
    endpoint=floor(n*r)
    A={endpoint-s for s in (0,1,4,5,16,17,20,21)}
    assert all(x in K for x in A)
    def near(x,w):
        return min(circle(angles(n,1,x)-r),circle(angles(n,1,x)+r))<=w
    eps=Q(sum(near(x,h) for x in A),len(A))-6*Q(sum(near(x,t) for x in K),len(K))-24*(h/t)**2
    assert eps>0
    f=max(range(1,4),key=lambda j: amplitude(n,K,A,j))
    assert f<1/(2*h) and amplitude(n,K,A,f)>=eps/6
    child=choose(K,A,n,1,f,eps/6)
    old,new=Q(len(A),len(K)),Q(len(A&child),len(child))
    assert new>=old*(1+eps/48)
    print(f"Face-to-axis bridge: positive gap {float(eps):.4f}; old harmonic {f}; density gain factor {float(new/old):.2f}")


if __name__=="__main__":
    test_exhaustive()
    test_boundary()
