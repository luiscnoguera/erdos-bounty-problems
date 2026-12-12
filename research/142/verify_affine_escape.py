"""Exact checks for rank-strip width and the coded-color family (#142 U4)."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from verify_branch import free, sig, cert


def width(points):
    """Minimum vertical strip width over all slopes, exact finite formula."""
    edges=[]; w=Q(0)
    for (i,c),(j,d) in combinations(sorted(set(points)),2):
        if i==j: w=max(w,abs(d-c))
        else: edges.append((j-i,d-c))
    for (l,u),(k,v) in combinations(edges,2):
        w=max(w,Q(abs(u*k-v*l),l+k))
    return w


def check_width():
    # Independent minimization at all breakpoints of the upper/lower envelopes.
    import random
    rng=random.Random(142)
    for _ in range(200):
        n=rng.randrange(3,9); xs=sorted(rng.sample(range(1,40),n))
        P=[(i,c) for i in range(1,n) for c in (xs[i-1],xs[i]-1)]
        slopes={Q(0)}|{Q(d-c,j-i) for (i,c),(j,d) in combinations(P,2) if i!=j}
        direct=min(max(c-s*i for i,c in P)-min(c-s*i for i,c in P) for s in slopes)
        assert width(P)==direct and width(P)>=max(xs[i]-xs[i-1]-1 for i in range(1,n))
    print('exact width formula: 200 breakpoint comparisons')


def params(d):
    m=2**d; a=m**d; R=d*(m//2-1)**2+1; C=2**d*R
    s=(C-1).bit_length(); L=2*3**s+1
    return m,a,R,C,L


def color(i,d,m,R):
    h=m//2; mask=norm=0
    for j in range(d):
        t=i%m; i//=m; mask|=(t//h)<<j; norm+=(t%h)**2
    return mask*R+norm


def code(c):
    v=0; p=1
    while c:
        v+=2*(c&1)*p; c>>=1; p*=3
    return v


def small_family(d):
    from collections import Counter
    m,a,R,C,L=params(d); N=2*L*a+1; r=2*a
    colors=[color(i,d,m,R) for i in range(a)]; fs=[code(c) for c in colors]
    A=[1+L*i+f for i,f in enumerate(fs)]
    assert all(f%2==0 and 0<=f<=(L-3)//2 for f in fs)
    assert all(r*x%N==2*a*(1+f)-i for i,(x,f) in enumerate(zip(A,fs)))
    assert len({sig(N,(1,r),x) for x in A})<=2
    if d<=3: assert free(N,set(A))
    # All old-axis intervals have |length-L*count|<=2L, sampled endpoints.
    import random
    rng=random.Random(d)
    from bisect import bisect_left,bisect_right
    for _ in range(1000):
        lo,hi=sorted((rng.randint(1,L*a),rng.randint(1,L*a)))
        b=bisect_right(A,hi)-bisect_left(A,lo)
        assert abs(hi-lo+1-L*b)<=2*L
    chosen,b=Counter(colors).most_common(1)[0]; f=code(chosen)
    assert b*C>=a and L>C
    inds=[i for i,c in enumerate(colors) if c==chosen]
    low=2*a*(1+f)-(a-1); high=2*a*(1+f)
    # Actual cell K' consists of one point per high rank, no ambient expansion.
    K={1+L*i+f for i in range(a)}; B={1+L*i+f for i in inds}
    assert all(low<=r*x%N<=high for x in K) and B==set(A)&K
    assert len(K)==a and len(B)==b and Q(b,a)>=Q(1,C)
    assert all((low<=r*x%N<=high)==(ff==f) for i,ff in enumerate(fs) for x in [1+L*i+ff])
    # Two enclosing regions: at least one is nondecreasing, and cell is maximal density.
    left=sum(ff<=f for ff in fs); right=sum(ff>=f for ff in fs)
    assert max(Q(left,a*(f+1)),Q(right,a*(L-f)))>=Q(1,L)
    assert max(Q(left,a*(f+1)),Q(right,a*(L-f)))<=Q(b,a)
    # Check every consecutive block via its highest varying digit and actual rank gap.
    def gap_tree(xs):
        if len(xs)<=2:return
        j=max(range(len(xs)-1),key=lambda j:xs[j+1]-xs[j]); g=xs[j+1]-xs[j]-1
        assert g>=len(xs)  # maximal gap >= every subblock size crossing it
        gap_tree(xs[:j+1]);gap_tree(xs[j+1:])
    gap_tree(inds)
    if b<=100: assert cert(N,K,B,(1,r),2)
    print('coded family d,a,L,colors,b',d,a,L,C,b)


def large_symbolic(d=8,H=2):
    import numpy as np
    m,a,R,C,L=params(d);h=m//2
    # A norm-class count via exact polynomial coefficients, no enumeration of a.
    coeff=np.array([1],dtype=np.int64)
    assert h**d<2**63
    for _ in range(d):
        out=np.zeros(len(coeff)+(h-1)**2,dtype=np.int64)
        for z in range(h):out[z*z:z*z+len(coeff)]+=coeff
        coeff=out
    assert int(coeff.sum())==h**d
    b=int(coeff.max()); norm=int(coeff.argmax()); f=code(norm)
    B0=27*H*(L-1); T=144*H*L
    assert a>T and a>B0+2 and b*C>=a and L>C
    # Power-of-two median sizes: all depths with b>T are faulty, independently of side.
    forced=sum(a>>t>T for t in range(d*d))
    print('symbolic large d,a,L,C',d,a,L,C)
    print('old-axis max entry A, packing lower bound, forced median faults',B0,a//(B0+1),forced)
    print('fresh color norm,b,q,p,beta/alpha',norm,b,Q(b,a),Q(1,L),Q(b*L,a))
    assert f<=(L-3)//2


def old_large_seed():
    import numpy as np
    P=3**22;r=19612169989;x=np.array([0],dtype=np.int64)
    for i in range(22):x=np.concatenate((x,x+3**i))
    y=((x%100000)*r%P+((x//100000)*r%P)*100000)%P+1
    y.sort();a=len(y);gaps=np.diff(y)-1;g=int(gaps.max()); assert (a,g)==(4194304,104361)
    # Max-gap tree: only the root fails the old all-block gap test above size 36.
    stack=[(0,a)];bad=[];nodes=0
    while stack:
        l,u=stack.pop();b=u-l
        if b<=36:continue
        j=l+int(np.argmax(gaps[l:u-1]));gg=int(gaps[j]);nodes+=1
        if 36*gg<b:bad.append((l,u,gg))
        stack.extend(((l,j+1),(j+1,u)))
    assert bad==[(0,a,g)]
    L=36*g+1; i,j,k=437309,3671802,3756996
    assert a-L+1<=i<j<k<L
    c,e,f=(int(y[t-1]) for t in (i,j,k))
    D=Q(abs((e-c)*(k-i)-(f-c)*(j-i)),k-i)
    assert (c,e,f)==(3271020302,27472165627,28107992314)
    assert D>=Q(a,36)
    print('prior large seed: bad max-gap nodes, chord width lower bound',len(bad),D,'checked nodes',nodes)


if __name__=='__main__':
    import sys
    check_width()
    for d in (2,3,4):small_family(d)
    large_symbolic()
    if '--large' in sys.argv:old_large_seed()
