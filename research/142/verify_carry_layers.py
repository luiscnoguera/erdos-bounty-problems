"""Exact finite checks for U4 carry-layer selection (k=3)."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from math import gcd


def free(N,A):
    return all((x+z)*pow(2,-1,N)%N not in A for x,z in combinations(A,2))


def rank(rows):
    rows=[list(map(Q,row)) for row in rows]; k=0
    if not rows:return 0
    for j in range(len(rows[0])):
        i=next((i for i in range(k,len(rows)) if rows[i][j]),None)
        if i is None:continue
        rows[k],rows[i]=rows[i],rows[k]
        v=rows[k][j];rows[k]=[x/v for x in rows[k]]
        for i in range(k+1,len(rows)):
            v=rows[i][j]
            if v:rows[i]=[a-v*b for a,b in zip(rows[i],rows[k])]
        k+=1
        if k==len(rows):break
    return k


def arank(N,K,axes):
    V=[tuple(r*x%N for r in axes) for x in sorted(K)]
    return rank([[a-b for a,b in zip(v,V[0])] for v in V[1:]])


def carries(N,K,axes,r,u,c):
    assert (u*r+sum(s*t for s,t in zip(axes,c)))%N==0
    V={x:sum(t*(s*x%N) for s,t in zip(axes,c)) for x in K}
    y={x:r*x%N for x in K};J={};layers=defaultdict(set)
    for x in K:
        z=u*y[x]+V[x];assert z%N==0
        J[x]=z//N;layers[J[x]].add(x)
    F={x:N*J[x]+y[x] for x in K};d=arank(N,K,axes);ax=axes+(r,)
    assert arank(N,K,ax)<=d+1
    assert len({tuple(s*x%N%2 for s in ax) for x in K})<=2**(d+1)
    for j,I in layers.items():
        assert I=={x for x in K if j*N<=F[x]<(j+1)*N}
        assert arank(N,I,ax)<=d
        assert len({tuple(s*x%N%2 for s in ax) for x in I})<=2**d
    W=max(V.values())-min(V.values())
    assert len(layers)<=1+((u*(N-1)+W)//N)
    if W<N:
        ordered=sorted(layers.items())
        assert all(max(y[x] for x in I)<min(y[x] for x in L)
                   for (_,I),(_,L) in zip(ordered,ordered[1:]))
    return y,J,F,layers,d,W


def select(N,K,A,axes,r,u,c,delta,trim):
    y,J,F,layers,d,W=carries(N,K,axes,r,u,c)
    a,m=len(A),len(K); q=lambda I:Q(len(A&I),a);p=lambda I:Q(len(I),m)
    kept=[];mass=Q(0)
    for j in sorted(layers,key=lambda j:(-len(A&layers[j]),j)):
        kept.append(j);mass+=q(layers[j])
        if trim and mass>=1-delta/8:break
    eta=1-mass;B=len(kept);assert eta<=delta/8
    best=None;score=Q(-2)
    for j in kept:
        I=layers[j];ys=sorted({y[x] for x in I})
        for i in range(len(ys)):
            for h in range(i,len(ys)):
                L={x for x in I if ys[i]<=y[x]<=ys[h]}
                s=q(L)-(1+delta/4)*p(L)
                if s>score:best,score=L,s
    assert score>=(delta/4-eta)/(2*B)>0
    I=best;assert q(I)>=delta/(16*B) and q(I)/p(I)>=1+delta/4
    assert p(I)>=Q(a,m)*q(I)
    lo=min(F[x] for x in I);hi=max(F[x] for x in I)
    assert I=={x for x in K if lo<=F[x]<=hi}
    P={x for x in K if F[x]<=hi};S={x for x in K if F[x]>=lo}
    E=max((P,S),key=lambda L:q(L)-p(L))
    assert E!=K and I<=E and q(E)>p(E)
    assert arank(N,I,axes+(r,))<=d
    return B,len(layers),W<N


def examples():
    N=1009;axes=(1,7);K={x for x in range(1,505) if 7*x%N<400}
    A={5,7,29,33,47,157,163,165,171,183,197,289,291,299,303,329}
    r,u,c=503,2,(3,0);assert A<=K and free(N,A) and len(K)==228
    y,J,F,L,d,W=carries(N,K,axes,r,u,c);I=L[1]
    assert d==2 and W==1464 and sorted((j,len(S)) for j,S in L.items())==[(1,82),(2,112),(3,34)]
    assert A<=I and arank(N,I,axes+(r,))==2
    assert len({z-x for x,z in zip(sorted(I),sorted(I)[1:])})>1
    assert (min(y[x] for x in I),max(y[x] for x in I))==(2,503)
    assert 488 in L[2] and 2<=y[488]<=503 and I=={x for x in K if F[x]<2*N}
    # Exact analytic lower bound on the centered sine witness: 6 A points
    # in [N/8,3N/8], remaining phases in [0,N/2], four odd-length K runs.
    assert sum(N<=8*y[x]<=3*N for x in A)==6 and all(2*y[x]<N for x in A)
    assert sum(x-1 not in K for x in K)==4 and all((2*r+3)%N==0 for _ in [0])
    assert Q(1,4)-Q(4,len(K))-Q(33,7*N)>Q(1,5)
    assert select(N,K,A,axes,r,u,c,Q(1,5),True)[0]==1
    print('overlapping nonprogression example: layer sizes, q,p, delta lower bound',
          [len(L[j]) for j in sorted(L)],1,Q(len(I),len(K)),Q(1,5))
    # Crossing a multiple of N is harmless when oscillation is less than N.
    N=7;K={1,2,3};A={1,3};y,J,F,L,d,W=carries(N,K,(1,),2,2,(3,))
    assert W==6 and list(sorted(L))==[1,2,3] and all(len(I)==1 for I in L.values())
    assert {x for x in K if (3*x)%2==1}=={1,3}
    print('crossing but separated carries: N=7, carry labels',J)
    # Noncoprime denominator: exact order-three character, constant old functional.
    N=303;K=set(range(1,151));A={1+6*sum(3**j for j in range(3) if mask>>j&1) for mask in range(8)}
    assert A<=K and free(N,A) and gcd(3,N)>1
    y,J,F,L,d,W=carries(N,K,(1,),101,3,(0,))
    assert W==0 and all(len(I)==50 for I in L.values()) and len({J[x] for x in A})==1
    assert select(N,K,A,(1,),101,3,(0,),Q(1),True)[0]==1
    print('noncoprime denominator: N=303, u=3, three exact phase fibers')


def random_tests():
    rng=Random(142);rows=trimmed=separated=noncoprime=overlap=0
    for _ in range(600):
        N=rng.randrange(9,85,2);s=rng.randrange(1,N);j=rng.randrange(1,N+1)
        axes=(1,s);K={x for x in range(1,(N+1)//2) if s*x%N<j}
        if len(K)<3:continue
        A=set()
        for x in rng.sample(sorted(K),len(K)):
            if rng.randrange(2) and free(N,A|{x}):A.add(x)
        if not A:continue
        u=rng.randrange(1,9)
        if gcd(N,u)==1 and rng.randrange(2):
            c=(rng.randint(-5,5),rng.randint(-5,5));r=(-sum(a*b for a,b in zip(axes,c))*pow(u,-1,N))%N
        else:
            r=rng.randrange(1,N);c2=rng.randint(-3,3);c1=(-u*r-c2*s)%N
            if 2*c1>N:c1-=N
            c=(c1,c2)
        if not r:continue
        # f=+1 on an arc and -1 outside, with sign chosen for positive mean difference.
        # Its superlevel sets have at most two ordinary phase intervals, exactly.
        lo,hi=sorted((rng.randrange(N),rng.randrange(N)))
        I={x for x in K if lo<=r*x%N<=hi}
        delta=2*abs(Q(len(A&I),len(A))-Q(len(I),len(K)))
        if not delta:continue
        B,L,sep=select(N,K,A,axes,r,u,c,delta,False)
        b,_,_=select(N,K,A,axes,r,u,c,delta,True)
        rows+=1;trimmed+=b<B;separated+=sep;noncoprime+=gcd(N,u)>1
        y,J,F,layers,d,W=carries(N,K,axes,r,u,c)
        ordered=sorted(layers.items())
        overlap+=any(max(y[x] for x in I)>=min(y[x] for x in L) for (_,I),(_,L) in zip(ordered,ordered[1:]))
    print('exact selection rows, genuinely trimmed, short-oscillation, noncoprime, overlapping',rows,trimmed,separated,noncoprime,overlap)


if __name__=='__main__':
    examples();random_tests()
