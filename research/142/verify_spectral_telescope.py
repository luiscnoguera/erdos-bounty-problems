"""Finite arithmetic checks for the observation and midpoint examples."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, cos, isqrt, log, pi


def test_tree():
    count=0
    for mask in range(1, 1<<9):
        A={i for i in range(9) if mask>>i&1}
        levels=[lambda x:0, lambda x:x%2, lambda x:(x%2,x//4),
                lambda x:(x%2,x//4,x%3), lambda x:x]
        running=0.0
        volume=0.0
        for i in A:
            ratio=Q(1)
            spatial=Q(1)
            for f,g in zip(levels,levels[1:]):
                K={x for x in range(9) if f(x)==f(i)}
                C={x for x in K if g(x)==g(i)}
                p=Q(len(C),len(K))
                q=Q(len(C&A),len(K&A))
                ratio*=q/p
                spatial*=p
                running+=log(q/p)/len(A)
                volume-=log(p)/len(A)
            assert ratio==Q(9,len(A))
            assert spatial==Q(1,9)
        assert abs(running-log(Q(9,len(A)))) < 1e-11
        assert abs(volume-log(9))<1e-11
        count+=1
    print(f"Partition accounting: {count} nonempty targets")


def test_crt():
    primes=[37,41,43,47,53,59,61,67,71,73,79,83,89,97]
    alph=Q(1,2)
    for p in reversed(primes):
        residues=sorted(range(1,p),key=lambda r:(min(r,p-r),r))[:(p-1)//2]
        alph=(len(residues)+alph)/p
        assert alph==Q(1,2)
        real=2*(sum(cos(2*pi*r/p) for r in residues)+.5)/p
        assert real>=float(Q(1,3)-Q(3,p))
        assert real>=.25
    print(f"Unweighted bad chain: {len(primes)} consecutive witnesses")


def test_pivots():
    count=0
    for n in (5,7,9):
        inv=pow(2,-1,n)
        for mask in range(1<<n):
            A={i for i in range(n) if mask>>i&1}
            if len(A)<2:
                continue
            R={x:{(x+y)*inv%n for y in A if y!=x} for x in A}
            if any(A & s for s in R.values()):
                continue
            q=[Q(sum(y in s for s in R.values()),len(A)) for y in range(n)]
            mu=Q(len(A)-1,n)
            second=sum(z*z for z in q)/n
            assert sum(q)/n==mu
            m=ceil(1/mu)
            exact=sum(1-(1-z)**m for z in q)/n
            avg=sum(Q(len(set().union(*(R[x] for x in xs))),n)
                    for xs in product(A,repeat=m))/len(A)**m
            assert exact==avg
            assert exact >= m*mu**2/(mu+m*second) >= 1/(1+second/mu**2)
            count+=1
    print(f"Exact pivot expectations: {count} cyclic AP-free targets")


def test_histogram():
    A=[2*x for x in (0,1,4,5,11,13)]
    B=[2*x for x in (0,1,2,6,10,13)]
    def values(S):
        m=Counter((x+y)//2 for x,y in product(S,repeat=2))
        assert {x for x,v in m.items() if v%2}==set(S)
        return (sum(m.values()),sum(x*x for x in m.values()),
                sum(x-1 for x in m.values() if x%2))
    assert values(A)[:2]==values(B)[:2]
    assert values(A)[2]==0 and values(B)[2]==4
    print(f"Equal first two midpoint moments: {values(A)[:2]}; directed AP counts: 0 and 4")


    def cyclic(S):
        m=Counter((x+y)*12%23 for x,y in product(S,repeat=2))
        assert {x for x,v in m.items() if v%2}==set(S)
        return tuple(sum(v**j for v in m.values()) for j in (1,2,3)), sum(v-1 for v in m.values() if v%2)
    assert cyclic((0,2,3,5,9,11))==((36,90,270),0)
    assert cyclic((0,2,3,4,6,11))==((36,90,270),8)
    print("Equal first three midpoint moments: (36, 90, 270); directed AP counts: 0 and 8")
    for t in (2,3):
        n=23**t
        inv=pow(2,-1,n)
        for digits, count in [((0,2,3,5,9,11),0),((0,2,3,4,6,11),14**t-6**t)]:
            S=[sum(x*23**i for i,x in enumerate(xs)) for xs in product(digits,repeat=t)]
            m=Counter((x+y)*inv%n for x,y in product(S,repeat=2))
            assert tuple(sum(v**j for v in m.values()) for j in (1,2,3))==(36**t,90**t,270**t)
            assert sum(v-1 for v in m.values() if v%2)==count
    print("Radix-23 amplification checked at 2 and 3 digits")
    for t in (1,2):
        n=79**t
        inv=pow(2,-1,n)
        for digits, count in [((2,4,9,10,22,26,28,32,33,37,39),0),((0,3,7,13,18,19,21,23,28,36,39),27**t-11**t)]:
            S=[sum(x*79**i for i,x in enumerate(xs)) for xs in product(digits,repeat=t)]
            m=Counter((x+y)*inv%n for x,y in product(S,repeat=2))
            assert tuple(sum(v**j for v in m.values()) for j in (1,2,3,4))==tuple(v**t for v in (121,367,1363,5851))
            assert sum(v-1 for v in m.values() if v%2)==count
    print("Equal first four midpoint moments with unequal AP counts, checked through two digits")


def test_thin_child():
    width=Q(1,128)
    for n in (1000003, 1000033, 1000037):
        L=isqrt(n)
        eps=Q(2*L-1,n)
        assert eps < width
        child=[x for x in range(ceil(n*width)) if Q(2*x,n)<eps]
        assert child==list(range(L))
        for B in (1,4,8,16,128):
            supp={(a+2*b)%n for a in range(-B,B+1) for b in range(-B,B+1)}
            assert len(supp)==6*B+1
    print("Thin child: exact sizes and 15 coefficient-support checks")


def test_factorial():
    checks=0
    for m in range(121):
        true=m-1 if m%2 else 0
        partial=0
        for j in range(3,121):
            partial+=(-1)**(j+1)*(j-2)*2**(j-2)*comb(m,j)
            assert partial>=true if j%2 else partial<=true
            checks+=1
        assert partial==true
        for R in range(1,17):
            residue=sum((-1)**(j+1)*(j-2)*2**(j-2)*comb(m,j) for j in range(3,R+2))
            assert (residue-true) % (2**R)==0
    print(f"Signed factorial hierarchy: {checks} integer truncations")


def test_odd_lengths():
    for mask in range(1<<8):
        A={x for x in range(8) if mask>>x&1}
        for s in (1,2,3):
            M={y:sum(all(y+i*d in A and y-i*d in A for i in range(1,s+1))
                     for d in range(-7,8)) for y in range(8)}
            assert {y for y,m in M.items() if m%2}==A
            direct=sum(all(x+j*d in A for j in range(2*s+1))
                       for x in A for d in range(-7,8) if d)
            assert sum(m-1 for m in M.values() if m%2)==direct
    print("Odd lengths 3, 5, 7: 768 finite interval checks")


if __name__=="__main__":
    test_tree()
    test_crt()
    test_pivots()
    test_histogram()
    test_thin_child()
    test_factorial()
    test_odd_lengths()
