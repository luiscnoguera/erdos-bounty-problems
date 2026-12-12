"""Exact arithmetic checks of one-bit tests, masks, and residue collisions."""
from collections import Counter
from itertools import product


def aps(A):
    A=set(A)
    return [(x,(x+z)//2,z) for x in A for z in A
            if x<z and (x+z)%2==0 and (x+z)//2 in A]


def hist(A,n):
    inv=pow(2,-1,n)
    multiplicity=Counter((a+b)*inv%n for a,b in product(A,repeat=2))
    H=Counter(multiplicity.values())
    H[0]=n-len(multiplicity)
    return H


def test_bool_masks():
    n=9
    count=0
    sharp=0
    for a_mask in range(1<<n):
        A=[a for a in range(n) if a_mask>>a&1]
        triples=aps(A)
        passed=0
        for m in range(1<<len(A)):
            B=[a for i,a in enumerate(A) if m>>i&1]
            bits=0
            for x,y,z in triples:
                bits^=int(x in B and y in B and z in B)
            c=Counter((a+b) for a,b in product(B,repeat=2))
            by_mod4=sum((c[2*y]%4)//2 for y in B)%2
            assert bits==by_mod4
            passed+=bits
            count+=1
        if triples:
            assert passed*8>=1<<len(A)
        else:
            assert passed==0
        if len(triples)==1:
            assert 8*passed==1<<len(A)
            sharp+=1
    print(f"Boolean masks: {count} tests; sharpness on {sharp} sets")


def gf(a,b):
    out=0
    while b:
        if b&1:
            out^=a
        a<<=1
        if a&16:
            a^=0b10011 # irreducible t^4+t+1, multiplication in F_16
        b>>=1
    return out


def powers(u,n):
    out=[1]
    for _ in range(n-1):
        out.append(gf(out[-1],u))
    return out


def first_split(A,l,r,U,V):
    if r-l<2:
        return 0
    m=(l+r)//2
    coef=[0]*(2*(r-l))
    for x in range(l,m):
        if x in A:
            for z in range(m,r):
                if z in A:
                    coef[x+z-2*l]^=gf(U[x],V[z])
    out=0
    for y in range(l,r):
        if y in A:
            out^=coef[2*(y-l)]
    return out^first_split(A,l,m,U,V)^first_split(A,m,r,U,V)


def test_field():
    n=7
    count=0
    P=[powers(u,n) for u in range(16)]
    for mask in range(1<<n):
        A={a for a in range(n) if mask>>a&1}
        triples=aps(A)
        zeros=0
        for U,V in product(P,repeat=2):
            via=first_split(A,0,n,U,V)
            brute=0
            for x,y,z in triples:
                brute^=gf(U[x],V[z])
            assert via==brute
            zeros+=via==0
            count+=1
        assert zeros==256 if not triples else zeros<=16*(2*n-2)
    print(f"Field split: {count} exact evaluations")


def digit_product(first,D,r):
    return [sum(a*23**i for i,a in enumerate(xs))
            for xs in product(first,*([D]*r))]


def test_hist_collisions():
    for r in range(1,5):
        N=23**(r+1)
        A=digit_product((0,1,3),(0,1,4,10),r)
        B=digit_product((0,1,2),(0,1,4,10),r)
        h,g=hist(A,N),hist(B,N)
        assert all((h[m]-g[m])%(2**r)==0 for m in h.keys()|g.keys())
        assert sum((m-1)*h[m] for m in h if m%2)==0
        assert sum((m-1)*g[m] for m in g if m%2)==2*4**r
    print("Full histogram collisions modulo 2, 4, 8, 16")


def test_pointwise():
    for r in range(1,6):
        A=[0]+[sign*4**j for sign in (-1,1) for j in range(1,2**(r-1)+1)]
        c=Counter(x+y for x,y in product(A,repeat=2))
        assert c[0]==1+2**r and all(c[2*y]==1 for y in A if y)
        assert len(aps(A))==2**(r-1)
    print("Pointwise collisions at five precisions")


if __name__=="__main__":
    test_bool_masks()
    test_field()
    test_hist_collisions()
    test_pointwise()
