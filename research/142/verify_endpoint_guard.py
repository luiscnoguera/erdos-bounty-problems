"""Exact checks. Use the cut discrepancy itself in place of its Fourier lower bound."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

def free(A, n):
    return all((2*y-x) % n not in A for x in A for y in A if x != y)

def sig(x, modes, n):
    return tuple((r*x % n) % 2 for r in modes)

def energy(counts):
    return sum(b*b for b in counts.values())

def check(n, K, A, modes, r):
    a, m = len(A), len(K)
    new = modes if r in modes else modes + (r,)
    old = Counter(sig(x, modes, n) for x in K)
    counts = Counter(sig(x, new, n) for x in A)
    core = max(counts, key=counts.get)
    inv = (n+1)//2
    cuts = []
    for t in range(1,n+1):
        for side in (True, False):
            J = {x for x in K if (r*x % n < t) == side}
            B = A & J
            p, q = F(len(J),m), F(len(B),a)
            tail = F(sum(sig(x,new,n) != core for x in B),a)
            b = max(Counter(sig(x,new,n) for x in B).values(),default=0)
            cuts.append((q-p,max(0,2*tail-p),2*b >= len(B),t,side))
            if not B:
                continue
            c = Counter(sig(x,new,n) for x in J)
            assert all((x+z)*inv % n in J-A for x,z in combinations(B,2)
                       if sig(x,new,n)==sig(z,new,n))
            e = 0
            for s,u in old.items():
                v = [w for j,w in c.items() if j[:len(s)] == s]
                if v:
                    e += u*u*F(sum(v),u)**2*sum(F(w,sum(v))**2 for w in v)
            assert e == energy(c)
            assert F(len(B)**2*energy(c),len(J)**3) == F(a*a*energy(old),m**3)*q*q*e/(p**3*energy(old))
    D = sum(c[1] for c in cuts)/n
    V = sum(c[0] for c in cuts if c[0]>0)/n
    peak = max(c[0] for c in cuts)
    if V and 2*D <= V:
        assert any(good and d>=V/2 for d,_,good,_,_ in cuts)
    return D,V,peak,any(good and d==peak for d,_,good,_,_ in cuts)

K = set(range(150))
A = {6*x for x in (0,1,3,4,9,10,12,13)} | {1,4}
assert free(A,303)
assert check(303,K,A,(1,101),101)[:3] == (0,F(4,15),F(7,15))
assert check(303,K,A,(1,),101)[:3] == (0,F(4,15),F(7,15))
total = accepted = 0
bad = None
for n in (9,11,13,15):
    K = set(range(n))
    for a in (3,4,5):
        for xs in combinations(range(n),a):
            A = set(xs)
            if not free(A,n):
                continue
            for r in range(2, min(n,5)):
                D,V,peak,ok = check(n,K,A,(1,),r)
                total += 1
                accepted += bool(V and 2*D<=V)
                if not ok and peak and bad is None:
                    bad = (n,xs,r,peak)
assert bad
print(total,accepted,bad)

def obstruction():
    # Common denominator 11*5*4. Test every single-label core.
    A = {1,2,4,5}
    K = set(range(1,6))
    assert free(A,11)
    pairs = []
    for r in range(1,11):
        label = {x:sig(x,(1,r),11) for x in A}
        tests = []
        for core in set(label.values()):
            V = E = 0
            for t in range(1,12):
                for side in (True,False):
                    I = {x for x in K if (r*x % 11 < t)==side}
                    p = 4*len(I)
                    q = 5*len(A & I)
                    tail = 5*sum(label[x]!=core for x in A & I)
                    V += max(0,q-p)
                    E += max(0,2*tail-p)
            tests.append((V,E))
        pairs.append(min(tests))
    assert pairs == [(6,12),(12,24),(22,122),(22,122),(13,66)] + [
        (13,66),(22,122),(22,122),(12,24),(6,12)]
    assert all(2*e>v for v,e in pairs)

obstruction()

for n,m,T in [(51,24,(0,1,3,4)), (87,42,(0,1,3,4,9,10,12,13))]:
    B = {3*x for x in T}
    assert free(B,n)
    J = set(range(0,m,3))
    counts = Counter(sig(x,(1,n//3),n) for x in J)
    guard = F(len(B)**2*energy(counts),len(J)**3)
    assert guard == (1 if n==51 else F(16,7))
