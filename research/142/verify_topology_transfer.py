"""Finite exact verification of transferred certificates."""
from itertools import combinations,product
from fractions import Fraction as Q
from math import gcd


def ap(A):
    x,y,z=sorted(A)
    return x+z==2*y


def pairs():
    count=0
    for n in range(7,81):
        for u,v in combinations(range(1,n+1),2):
            if u>=3:
                A,B={u-2,u-1,u},{u-2,u-1,v}
            elif v<=n-2:
                A,B={v,v+1,v+2},{u,v+1,v+2}
            else:
                A,B={u,u+1,u+2},{v,u+1,u+2}
            assert len(A)==len(B)==3 and ap(A) and not ap(B)
            assert sorted(0 if a in (u,v) else a for a in A)==sorted(0 if b in (u,v) else b for b in B)
            count+=1
    print(f"Exact fixed-cardinality quotient collisions: {count}")


def midpoint():
    tests=0
    for mask in range(1,1<<11):
        A={i for i in range(11) if mask>>i&1}
        if len(A)==1:
            continue
        D=A
        for _ in range(10):
            E=D|{(x+y)//2 for x,y in product(D,repeat=2) if (x+y)%2==0}
            if E==D:
                break
            D=E
        g=gcd(*(x-min(A) for x in A))
        while g%2==0:
            g//=2
        assert D==set(range(min(A),max(A)+1,g))
        tests+=1
    print(f"Exact midpoint closures: {tests}")


def screening():
    checks=0
    for n,i,j,a,b in product((61,83,101,127),(1,2,3),(1,4,6),(5,8,10),(5,6,9)):
        def lift(f,x):
            z=f*x%n
            return Q(z-n if 2*z>n else z,n)
        K=[x for x in range(n) if abs(lift(i,x))<=Q(1,a) and abs(lift(j,x))<=Q(1,b)]
        for c,d in product(range(1-a//2,a//2),range(1-b//2,b//2)):
            vals=[c*lift(i,x)+d*lift(j,x) for x in K]
            assert max(vals)-min(vals)<=2
            assert all((v-Q((c*i+d*j)*x,n)).denominator==1 for v,x in zip(vals,K))
            checks+=1
    print(f"Exact old-band oscillation and lifts: {checks}")


if __name__=="__main__":
    pairs()
    midpoint()
    screening()

def repair():
    from collections import Counter
    checked=0
    for k,M,R in product((3,4,5),(4,6,10),(80,130,240)):
        old={1,2,4}
        B={1+sum(4**i for i in range(4) if mask>>i&1)
           for mask in range(16)}
        lower=k*M+1
        shifts=range(lower,R+1)
        counts=Counter(a+z-2*y for a in old for y,z in combinations(sorted(B),2))
        t=min(shifts,key=lambda t:counts[t])
        assert counts[t]<=Q(len(old)*len(B)*(len(B)-1),2*len(shifts))
        bad={y+t for a in old for y,z in combinations(sorted(B),2) if t==a+z-2*y}
        A=old|({y+t for y in B}-bad)
        assert len(A-old)>=len(B)-counts[t]
        assert not any(all(x+j*(y-x) in A for j in range(k)) for x,y in combinations(sorted(A),2))
        checked+=1
    print(f"Exact finite prefix repairs for 3-, 4-, 5-APs: {checked}")


repair()
