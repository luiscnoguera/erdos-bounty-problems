"""Exact checks for residue folds and low-conductor blindness (#142, k=3)."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, lcm, ceil
from random import Random
from bisect import bisect_left, bisect_right
from verify_branch import free, sig
from verify_affine_escape import params, color, code


def fold(N, K, u):
    """K excludes 0. Return r and nonempty fibers in phase order."""
    assert K and min(K)>0 and max(K)<N and gcd(N,u)==1 and u>=2
    r=(-pow(u,-1,N))%N
    groups={}
    inv=pow(N,-1,u)
    for x in K:
        j=(x*inv)%u or u
        y=(j*N-x)//u
        assert (j*N-x)%u==0 and 0<=y<N and r*x%N==y
        assert (j-1)*N<u*y<j*N
        groups.setdefault(j,set()).add(x)
    cells=[groups[j] for j in sorted(groups)]
    assert set.union(*cells)==K
    assert all(len({x%u for x in I})==1 for I in cells)
    assert len(cells)==len({x%u for x in K})
    assert all(max(r*x%N for x in I)<min(r*x%N for x in J) for I,J in zip(cells,cells[1:]))
    return r,cells


def affine(N,K,axes):
    xs=sorted(K)
    return all(len({(r*y%N)-(r*x%N) for x,y in zip(xs,xs[1:])})<=1 for r in axes)


def heavy(N,A,axes,H):
    return len(A)<=H or H*max(Counter(sig(N,axes,x) for x in A).values())>=len(A)


def best_fold(N,K,A,D,L,axes,H=4):
    assert affine(N,K,axes) and len(K)>=L and A<=K and A
    assert all(y-x==D for x,y in zip(sorted(K),sorted(K)[1:]))
    r,cells=fold(N,K,D*L); ax=axes if r in axes else axes+(r,)
    assert len(cells)==L and all(len(I) in (len(K)//L,(len(K)+L-1)//L) for I in cells)
    I=max(cells,key=lambda I:Q(len(A&I),len(I))); C=A&I
    alpha=Q(len(A),len(K)); beta=Q(len(C),len(I)); p=Q(len(I),len(K));q=Q(len(C),len(A))
    assert beta>=alpha and q>=p>=Q(1,2*L)
    lo=min(r*x%N for x in I);hi=max(r*x%N for x in I)
    P={x for x in K if r*x%N<=hi};S={x for x in K if r*x%N>=lo}
    enclosures=[J for J in (P,S) if J!=K and heavy(N,A&J,ax,H) and Q(len(A&J),len(J))>=alpha]
    if H>=4 or len({sig(N,ax,x) for x in A})<=H:
        assert enclosures
    J=max(enclosures,key=lambda J:Q(len(A&J),len(J)))
    assert I<=J and beta>=Q(len(A&J),len(J))
    assert heavy(N,C,ax,H) and affine(N,I,ax)
    assert len({sig(N,ax,x) for x in I})<=2
    assert all(y-x==D*L for x,y in zip(sorted(I),sorted(I)[1:]))
    return I,C,ax,beta


def general_tests():
    cases=0
    for N in range(3,50,2):
        for u in range(2,N+3):
            if gcd(N,u)==1:
                fold(N,set(range(1,N)),u);cases+=1
    rng=Random(142);tests=0
    for _ in range(1000):
        N=rng.randrange(9,100,2);D=rng.randint(1,N-2);x0=rng.randint(1,N-1-D)
        if gcd(D,N)!=1:continue
        m=rng.randint(2,(N-1-x0)//D+1)
        K={x0+D*t for t in range(m)}
        A={x for x in K if rng.randrange(2)} or {x0}
        L=rng.randint(2,m)
        if gcd(D*L,N)!=1:continue
        best_fold(N,K,A,D,L,(1,));tests+=1
    roots=rows=0
    for n in range(3,10):
        N=2*n+1;K=set(range(1,n+1))
        for a in range(1,n+1):
            for tup in combinations(K,a):
                A=set(tup)
                if not free(N,A):continue
                roots+=1
                for L in range(2,n+1):
                    if gcd(L,N)!=1:continue
                    best_fold(N,K,A,1,L,(1,));rows+=1
    print('phase partitions, random progression states, AP-free roots, fold rows',cases,tests,roots,rows)


def examples():
    # H=2: unique densest fiber inaccessible by either binary enclosure.
    N=13;K=set(range(1,7));A={1,2,5,6};r,cells=fold(N,K,3);ax=(1,r)
    assert r==4 and free(N,A)
    I=max(cells,key=lambda I:Q(len(A&I),len(I))); assert I=={2,5}
    assert sum(Q(len(A&J),len(J))==1 for J in cells)==1
    lo=min(r*x%N for x in I);hi=max(r*x%N for x in I)
    P={x for x in K if r*x%N<=hi};S={x for x in K if r*x%N>=lo}
    assert (P,S)==({1,2,4,5},{2,3,5,6})
    assert all(Q(len(A&J),len(J))==Q(3,4) and not heavy(N,A&J,ax,2) for J in (P,S))
    # Rational slope u/v=5/2, independent of special padding.
    N=21;K=set(range(1,11));A={1,2,5,7,10};u,v=5,2
    assert free(N,A)
    z=[v*(x-1)-u*k for k,x in enumerate(sorted(A),1)];w=max(z)-min(z)
    assert w==3 and (w+1)*ceil(len(K)/u)<len(K)
    I,C,ax,beta=best_fold(N,K,A,1,u,(1,));assert beta==1 and len(C)==2
    print('H=2 obstruction and rational-strip escape verified')
    # Repeated fresh axes, H=4 fixed, non-special padding.
    d=7;n=3**d;N=2*n+5;D=1;K=set(range(1,n+1));axes=(1,)
    A={1+sum(3**j for j in range(d) if mask>>j&1) for mask in range(2**d)}
    assert free(N,A);alpha=Q(len(A),len(K));steps=0
    while len(A)>4:
        K,A,axes,beta=best_fold(N,K,A,D,3,axes);D*=3;steps+=1
        assert beta==alpha*Q(3,2);alpha=beta
    assert steps==d-2 and len(K)==9 and len(A)==4
    print('repeated folds: steps, axes, terminal M,a,density',steps,len(axes),len(K),len(A),alpha)


def blind(d,materialize=True):
    m,a,R,C,L0=params(d);B=lcm(*range(1,d+1));a0=a-a%B
    s=(C-1).bit_length(); L=2*B*3**s+1;n=L*a0;N=2*n+1
    assert B<=2**(3*d) and a0>=a//2 and a0%B==0 and L%B==1 and N%B==1
    assert all(a0%u==0 and n%u==0 and gcd(u,N)==1 for u in range(2,d+1))
    if materialize:
        colors=[color(i,d,m,R) for i in range(a0)]
        fs=[B*code(c) for c in colors]
        A=[1+L*i+f for i,f in enumerate(fs)]
        assert all(0<=f<L//2 and f%2==0 and f%B==0 for f in fs)
        if d<=3:assert free(N,set(A))
        for u in range(2,d+1):
            counts=Counter(x%u for x in A)
            assert len(counts)==u and set(counts.values())=={a0//u}
        rng=Random(d)
        for _ in range(1000):
            lo,hi=sorted((rng.randint(1,n),rng.randint(1,n)))
            b=bisect_right(A,hi)-bisect_left(A,lo)
            assert abs(hi-lo+1-L*b)<=2*L
        counts=Counter(colors);chosen=min(counts,key=lambda c:(-counts[c],c));b=counts[chosen];f=B*code(chosen)
        r=2*a0;K={1+L*i+f for i in range(a0)};I={x for x,c in zip(A,colors) if c==chosen}
        assert all(r*x%N==2*a0*(1+f)-i for i,x in enumerate(sorted(K)))
        assert I==set(A)&K and len({sig(N,(1,r),x) for x in A})<=2
        assert Q(b,a0)>Q(1,L) and b*C>=a0
        inds=[i for i,c in enumerate(colors) if c==chosen]
        def gap_tree(xs):
            if len(xs)<=2:return
            j=max(range(len(xs)-1),key=lambda j:xs[j+1]-xs[j]);assert xs[j+1]-xs[j]-1>=len(xs)
            gap_tree(xs[:j+1]);gap_tree(xs[j+1:])
        gap_tree(inds)
        print('blind family d, Q, a, L, largest color',d,B,a0,L,b)
    else:
        import numpy as np
        h=m//2;coeff=np.array([1],dtype=np.int64);assert h**d<2**63
        for _ in range(d):
            out=np.zeros(len(coeff)+(h-1)**2,dtype=np.int64)
            for z in range(h):out[z*z:z*z+len(coeff)]+=coeff
            coeff=out
        assert int(coeff.sum())==h**d
        b=int(coeff.max());norm=int(coeff.argmax())
        # Full half-pattern zero survives truncation; its maximal count is unchanged.
        assert (h-1)*(a-1)//(m-1)<a0 and b*C>=a0
        assert a0>148*2*L and a0>27*2*(L-1)
        print('symbolic blind d, Q, a, L, b, norm',d,B,a0,L,b,norm)
        print('fresh fold q,p,relative gain',Q(b,a0),Q(1,L),Q(b*L,a0))
        print('old-axis forced median faults',sum(a0//2**t>144*2*L for t in range(a0.bit_length())))


def second_moment_checks():
    # Pairwise uniformity of the affine group, exact first/second moments.
    p=31;A0={0,1,3,4,9,10,12,13};a=len(A0)
    tests=[set(range(1,k+1)) for k in (1,5,15,31)]
    tests += [{x for x in range(1,p+1) if x%u==f and x<=k}
              for u in (2,3,5) for f in range(u) for k in (10,20,31)]
    images=[{(r*x+t)%p or p for x in A0} for r in range(1,p) for t in range(p)]
    for S in tests:
        vals=[len(A&S) for A in images];mu=Q(a*len(S),p)
        var=Q(sum(x*x for x in vals),len(vals))-mu*mu
        assert Q(sum(vals),len(vals))==mu
        z=Q(len(S),p)
        assert var==a*z*(1-z)*Q(p-a,p-1)<=mu
    # Verify the transfer of measured simultaneous prefix error to cut error.
    p=257;N=2*p+1;A0={sum(3**j for j in range(4) if mask>>j&1) for mask in range(16)}
    A={(73*x+19)%p or p for x in A0};a=len(A);alpha=Q(a,p);B=8
    assert free(N,A)
    E=Q(0)
    for u in range(1,B+1):
        for f in range(u):
            c=k=0
            for x in range(1,p+1):
                if x%u==f:
                    c+=1;k+=x in A;E=max(E,Q(u,a)*abs(k-alpha*c))
    rng=Random(3142);rows=0
    for _ in range(500):
        D=rng.randint(1,B);f=rng.randrange(D);lo,hi=sorted((rng.randint(1,p),rng.randint(1,p)))
        K={x for x in range(lo,hi+1) if x%D==f};C=A&K
        if not C or not K:continue
        assert abs(len(C)-alpha*len(K))<=2*E*a/D
        axes=[1]+[(-pow(u,-1,N))%N for u in range(2,B+1) if u%D==0 and gcd(u,N)==1]
        for r in axes:
            ks=sorted(K,key=lambda x:r*x%N);k=0
            for c,x in enumerate(ks,1):
                k+=x in C
                # Unnormalised form of the theorem, also useful when E is large.
                assert abs(k-Q(c,len(K))*len(C))<=4*E*a/D
                rows+=1
    print('exact affine-group moments, cut-error rows, measured prefix error',len(tests),rows,E)


if __name__=='__main__':
    import sys
    general_tests();examples();second_moment_checks()
    for d in (2,3,4):blind(d)
    if '--large' in sys.argv:blind(8,False)
