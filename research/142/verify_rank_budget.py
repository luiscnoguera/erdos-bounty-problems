"""Exact finite checks for the convex-recognition rank and deletion budget."""
from itertools import product
from random import Random


def count(S,n):
    return sum((2*y-x)%n in S for x,y in product(S,repeat=2))


def cube(d):
    n=4**d
    A={sum(a*4**j for j,a in enumerate(x)) for x in product((0,1),repeat=d)}
    K={x for x in range(n) if all((x*4**j)%n<n//2 for j in range(d))}
    assert K==A and count(A,n)==len(A)
    assert len(A)**2==count(A,n)*2**d
    return n,K


def check_random():
    rng=Random(142)
    tried=0
    for n in range(15,41):
        for d in (1,2,3):
            for _ in range(8):
                freqs=[rng.randrange(n) for j in range(d)]
                cut=[rng.randrange(n//2,n+1) for j in range(d)]
                K={x for x in range(n) if all((x*a)%n<b for a,b in zip(freqs,cut))}
                if not K: continue
                A=set()
                for x in sorted(K):
                    B=A|{x}
                    if count(B,n)==len(B): A=B
                assert count(K,n)*2**d>=len(K)**2
                assert count(K,n)-count(A,n)<=3*len(K)*len(K-A)
                assert len(K)**2<=2**d*(len(A)+3*len(K)*len(K-A))
                tried+=1
    return tried


if __name__=="__main__":
    for d in range(1,7):
        cube(d)
    print("Six exact recognition threshold witnesses; deletion bound checked on",
          check_random(), "additional phase carriers.")
