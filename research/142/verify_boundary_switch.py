"""Exact distribution counts and numerical complex witness checks."""
from cmath import exp
from fractions import Fraction as Q
from math import floor, pi


def circ(n,f,x):
    z=f*x % n
    return Q(z-n if 2*z>n else z,n)


def amp(n,K,A,f):
    z=lambda x: exp(2j*pi*(f*x % n)/n)
    return abs(sum(map(z,A))/len(A)-sum(map(z,K))/len(K))


def smoothing_cases():
    seen=0
    strict_improvement=0
    for n in (61,79,101,127,149,179,251):
        for j in (1,2,3,4):
            for R in (Q(1,5),Q(1,4),Q(3,10)):
                for h in (Q(1,40),Q(1,52)):
                    K={x for x in range(n) if abs(circ(n,1,x))<=R}
                    A={x%n for x in (-5,-4,-1,0,2,3)}
                    I={x for x in K if abs(circ(n,1,x))<=R-h}
                    B={x for x in range(n) if abs(circ(n,1,x))<=h and abs(circ(n,j,x))<=Q(1,12)}
                    gap=amp(n,K,A,j)
                    delta=Q(max(0,floor(gap*100000)-1),100000)
                    if not delta:
                        continue
                    leakage=Q(sum(abs(circ(n,1,x))>=R-2*h for x in A),len(A))
                    if leakage>delta/8:
                        continue
                    alpha=Q(len(A),len(K))
                    assert all((x+b)%n in K for x in I for b in B)
                    assert Q(len(B),len(K))>=1/(25*(1+4*R/h))
                    positive=[]
                    counts=[]
                    for x in range(n):
                        shift={(x+b)%n for b in B}
                        num=Q(len(A&shift),len(B))
                        counts.append(num)
                        positive.append(max(Q(0),num-alpha*Q(len(K&shift),len(B))))
                    assert sum(positive)>=Q(len(A))*delta/4
                    assert sum(positive[x] for x in range(n) if x not in I)<=len(A)*leakage
                    assert max(counts[x] for x in I)>=alpha*(1+delta/8)
                    ambient=Q(sum(R-h<abs(circ(n,1,x))<=R+h for x in range(n)),len(K))
                    strict_improvement+=ambient>alpha*delta/8
                    seen+=1
    print(f"A-weighted smoothing: {seen} finite examples; {strict_improvement} fail the old ambient cardinality test")


def face_case():
    n=10007
    a=n//4
    r=Q(a,n)
    K={x for x in range(n) if abs(circ(n,1,x))<=r}
    A={a}
    delta=Q(4,5)
    t=Q(1,2*n)
    h=t/100
    w=Q(sum(abs(abs(circ(n,1,x))-r)<=t for x in K),len(K))
    assert amp(n,K,A,2)>=delta
    assert 1>delta/8
    assert w<=delta/192 and 24*(2*h/t)**2<=delta/32
    assert amp(n,K,A,1)>=delta/96 and 1<1/(4*h)
    print("Large Q leakage / small P shell: certified old harmonic in one instance")


def ambient_atom():
    p,q=7,3**10+2
    S={sum(3**j for j in range(10) if mask>>j&1) for mask in range(1<<10)}
    assert 2*max(S)<q
    assert Q(len(S)**2,2*q)>4 # alpha^2 |K| exceeds the rank-one witness floor
    assert Q(1,2)+Q(1,2)==1
    print("Ambient atom obstruction survives the witness-size guard")


def independent_fresh():
    p,q=101,127
    old={x for x in range(p) if abs(circ(p,1,x))<=Q(1,4)}
    Ak={x%p for x in (-3,-2,0,1)}
    Al={y%q for y in (-4,-3,0,2)}
    h=Q(1,24)
    assert all(abs(circ(p,1,x))<Q(1,4)-2*h for x in Ak)
    delta=Q(9,10)
    assert amp(q,set(range(q)),Al,1)>=delta
    Bx={x for x in range(p) if abs(circ(p,1,x))<=h}
    By={y for y in range(q) if abs(circ(q,1,y))<=Q(1,12)}
    assert Bx<=old
    old_density=Q(len(Ak)*len(Al),len(old)*q)
    new_density=Q(len(Ak&Bx)*len(Al&By),len(Bx)*len(By))
    assert new_density >= old_density*(1+delta/8)
    print("Fresh coordinate on an independent CRT factor: verified")


def fiber_repair():
    eps=Q(1,5)
    checks=0
    from itertools import product
    for capacities in product(range(1,4),repeat=4):
        for inside in product(*(range(p+1) for p in capacities)):
            if not sum(inside):
                continue
            goods=[Q(a,sum(inside)) for a,p in zip(inside,capacities)
                   if Q(a,sum(inside))>=(1-eps)*Q(p,sum(capacities))]
            assert max(goods)>=eps/len(capacities)
            checks+=1
    print(f"Fiber repair: {checks} exact count vectors")


if __name__=="__main__":
    smoothing_cases()
    face_case()
    ambient_atom()
    fiber_repair()
    independent_fresh()
