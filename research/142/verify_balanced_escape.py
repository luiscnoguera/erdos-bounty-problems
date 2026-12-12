"""Exact tests of fixed-median tolls and balanced rank-gap escape, #142 U4."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import isqrt
from verify_branch import cert, free, sig
from verify_entry import median


def heavy(N,A,axes,H):
    return len(A)<=H or H*max(Counter(sig(N,axes,x) for x in A).values())>=len(A)


def trim(a,H):
    return a//100 if a>2*H else 0


def central_cuts(K,A,H):
    ks=sorted(K); xs=sorted(A); a=len(xs); t=trim(a,H)
    ranks=[bisect_right(ks,x) for x in xs]
    j=max(range(t,a-t-1),key=lambda j:ranks[j+1]-ranks[j]-1)
    for c in sorted({ranks[j],ranks[j+1]-1}):
        yield frozenset(ks[:c]); yield frozenset(ks[c:])


def check_balanced(N,K,A,axes,H):
    a,m=len(A),len(K); assert a>H and cert(N,K,A,axes,H)
    I=max(central_cuts(K,A,H),key=lambda I:Q(len(A&I),a)-Q(len(I),m))
    q=Q(len(A&I),a);p=Q(len(I),m)
    assert q>=Q(1,max(100,2*H)) and q-p>=Q(a,37*H*m)
    assert p>=Q(a,m)*q and cert(N,I,A&I,axes,H)
    return I


def toll(N,K,A,axes,H,hybrid=False):
    """Return maximum product of q over fault edges (0 = no admissible path).
    Thus W=-log(product), with no logarithmic rounding in comparisons."""
    @lru_cache(None)
    def rec(K):
        C=A&K; a,m=len(C),len(K)
        if a<=H:return Q(1)
        if not heavy(N,C,axes,H):return Q(0)
        I,J,v=median(K,C)
        E=[(frozenset(B),abs(v)*36*H<a*a) for B in (I,J)]
        if hybrid:
            for B in central_cuts(K,C,H):
                q,p=Q(len(C&B),a),Q(len(B),m)
                if q>=Q(1,max(100,2*H)) and q-p>=Q(a,37*H*m):
                    E.append((B,False))
            # old-axis terminal escape: require the rational productive threshold
            for j in range(1,m):
                ks=sorted(K)
                for B in (frozenset(ks[:j]),frozenset(ks[j:])):
                    q,p=Q(len(C&B),a),Q(len(B),m)
                    if 0<len(C&B)<=H and q-p>=Q(a,37*H*m):
                        E.append((B,False))
        ans=Q(0)
        for B,fault in E:
            D=C&B; q,p=Q(len(D),a),Q(len(B),m)
            if not D or q<p or not heavy(N,D,axes,H):continue
            ans=max(ans,rec(B)*(q if fault else 1))
        return ans
    return rec(frozenset(K))


def small():
    roots=states=certified=improved=blocked=rescue=0
    for n in range(3,11):
        N=2*n+1;K=set(range(1,n+1))
        for a in range(3,n+1):
            for tup in combinations(K,a):
                A=set(tup)
                if not free(N,A):continue
                roots+=1
                for H in range(2,a):
                    for r in range(1,N):
                        axes=(1,) if r==1 else (1,r)
                        if not heavy(N,A,axes,H):continue
                        states+=1
                        old=toll(N,K,A,axes,H);new=toll(N,K,A,axes,H,True)
                        assert new>=old
                        if r==1:assert old>0
                        improved+=new>old;blocked+=old==0;rescue+=old==0 and new>0
                        if cert(N,K,A,axes,H):
                            check_balanced(N,K,A,axes,H);assert new==1;certified+=1
    print('small roots, heavy states, R states, strict toll improvements, blocked median states, rescued',roots,states,certified,improved,blocked,rescue)


def reachable_obstruction():
    N=21;K=set(range(1,11));A={1,3,7,9,10};H=2;ax=(1,5)
    assert free(N,A)
    I={x for x in K if 5*x%N<16};assert I=={1,2,3,5,6,7,9,10} and A<=I
    assert Q(1)-Q(len(I),len(K))==Q(1,5) and heavy(N,A,ax,H)
    P,S,v=median(I,A);assert P=={1,2,3,5,6} and v==-9
    assert not heavy(N,A&S,ax,H) and not cert(N,I,A,ax,H)
    assert toll(N,I,A,ax,H)==0 and toll(N,I,A,ax,H,True)==1
    J={1,2,3};assert J in central_cuts(I,A,H) and Q(2,5)-Q(3,8)==Q(1,40)
    print('reachable obstruction: fixed W=infinity, hybrid W=0; terminal q=2/5,p=3/8')
    # Whole-block gap plus a heavy root does not ensure a heavy winning side.
    N=15;K=set(range(1,8));A={2,4,5,7};ax=(1,12)
    assert free(N,A) and heavy(N,A,ax,2) and not cert(N,K,A,ax,2)
    gains=[]
    for I in central_cuts(K,A,2):
        q,p=Q(len(A&I),len(A)),Q(len(I),len(K))
        if q-p>=Q(len(A),74*len(K)):
            gains.append((q,p));assert not heavy(N,A&I,ax,2)
    assert set(gains)=={(Q(3,4),Q(5,7)),(Q(3,4),Q(4,7))}


def family(d,H=2):
    # S_d in [0,L-1]; no materialization of the huge interval.
    L=1;S=[0]
    for _ in range(d):
        B=3*L-2; S=[3*x for x in S]+[B+3*x for x in S];L=2*B
    a=len(S);assert (L,a)==((6**d+4)//5,2**d)
    assert S[0]==0 and S[-1]==L-1
    # Exact gap formula, implies R on every block (all blocks b>=3 contain an odd edge).
    for i in range(1,a):
        j=(i&-i).bit_length()-1
        assert S[i]-S[i-1]-1==3**(d-1-j)-1
    assert 18*H*(3**(d-1)-1)>=a
    if d<=9:assert free(2*L+1,{x+1 for x in S})
    # All admissible median branches, evaluated in interval coordinates.
    # At depth 0 both density-tie sides are included; afterwards only one wins.
    def walk(xs,lo,hi,t):
        b=len(xs);m=hi-lo+1
        if b<=H:return {0}
        k=b//2;c0=xs[k-1]-lo+1;c1=xs[k]-lo
        c=max((c0,c1),key=lambda c:abs(k*m-b*c));v=k*m-b*c
        assert c==c0 and m==2*c+(3**t-1)
        f=int(36*H*abs(v)<b*b)
        out=set()
        if v>=0:out|={f+w for w in walk(xs[:k],lo,lo+c-1,t+1)}
        if v<=0:out|={f+w for w in walk(xs[k:],lo+c,hi,t+1)}
        return out
    F=sum(18*H*(3**t-1)<2**(d-t) for t in range(d) if 2**(d-t)>H)
    assert walk(S,0,L-1,0)=={F}
    # New balanced rule: exact arithmetic, preserve R by contiguous blocks.
    xs=S;lo=0;hi=L-1;steps=0;alpha=Q(a,L)
    while len(xs)>H:
        b=len(xs);m=hi-lo+1;t=trim(b,H)
        j=max(range(t,b-t-1),key=lambda j:xs[j+1]-xs[j]-1)
        k=j+1;c0=xs[j]-lo+1;c1=xs[j+1]-lo
        c=max((c0,c1),key=lambda c:abs(k*m-b*c));v=k*m-b*c
        q,p=(Q(k,b),Q(c,m)) if v>0 else (Q(b-k,b),Q(m-c,m))
        assert q>=Q(1,max(100,2*H)) and q-p>=Q(b,37*H*m)
        if v>0:xs,hi=xs[:k],lo+c-1
        else:xs,lo=xs[k:],lo+c
        steps+=1
    assert steps<=Q(37*H+1)/alpha
    print('family d,a,M,alpha,faults (all paths),balanced steps',d,a,L,alpha,F,steps)


def prime_after(n):
    p=max(3,n+1)|1
    while any(p%d==0 for d in range(3,isqrt(p)+1,2)):p+=2
    return p


def small_doubling_model(B):
    """Direct finite version of the model in the note; no analytic bound tested."""
    S={x+y for x in B for y in B}; D={x-y for x in S for y in S}
    b=len(B); K=Q(len(S),b)
    assert len(D)<=K**4*b
    q=4*len(D);P=prime_after(max(q,max(map(abs,D))))
    bad={j%P for j in range(q,P,q)}|{(-j)%P for j in range(q,P,q)}
    lam=next(lam for lam in range(1,P) if all((lam*d)%P not in bad for d in D if d))
    points=[(x,lam*x%P) for x in B]
    halves=[[p for p in points if p[1]<=P//2],[p for p in points if p[1]>P//2]]
    C=max(halves,key=len); model={y%q for x,y in C}
    assert len(model)==len(C) and 2*len(C)>=b and Q(len(model),q)>=1/(8*K**4)
    for x,u in C:
        for y,v in C:
            for z,w in C:
                assert (u+v-2*w)%q!=0 or x+y==2*z
    return q,len(model)


def model_examples():
    count=0
    for n in range(1,10):
        for a in range(1,n+1):
            for t in combinations(range(1,n+1),a):
                B=set(t)
                if free(2*n+1,B):small_doubling_model(B);count+=1
    # A thin convex carrier in a large odd cyclic group, axis 1 and quotient row.
    d=1000003;L=44;N=d*(2*L+1);K={d*x for x in range(L)}
    A={d*x for x in (0,9,12,21,22,31,34,43)};axes=(1,2*L+1);H=2
    B={x for x in A if sig(N,axes,x)==(0,0)}
    assert free(N,A) and len(B)==4 and A<=K and heavy(N,A,axes,H)
    S={x+y for x in B for y in B}
    assert all(s%2==0 and s//2 in K for s in S)
    assert len(S)==9 and len(S)<=len(K)-len(A)+len(B)
    q,b=small_doubling_model(B)
    print('integer models checked',count,'thin carrier M,a,B,sumset,model q,b',len(K),len(A),len(B),len(S),q,b)
    # Without the heavy signature, even density one can have arbitrarily large K.
    primes=(5,7,11);N=5*7*11;axes=(1,)+tuple(N//p for p in primes)
    K={x for x in range(N) if all(x%p in (0,1) for p in primes)}
    assert len(K)==8 and free(N,K) and len({sig(N,axes,x) for x in K})==8


def large():
    import numpy as np
    P=3**22;r=19612169989;x=np.array([0],dtype=np.int64)
    for i in range(22):x=np.concatenate((x,x+3**i))
    y=((x%100000)*r%P+((x//100000)*r%P)*100000)%P+1
    y.sort();a=len(y);gaps=np.diff(y)-1;assert a==2**22 and int(gaps.max())==104361
    # Prior R-defective seed, after a certified half-entry from EntryTransversal.
    xs=y[:a//2];lo=1;hi=int(xs[-1]);steps=0;alpha=Q(len(xs),hi)
    def good(l,u):
        if u-l<=36:return True
        j=l+int(np.argmax(gaps[l:u-1]))
        return 36*int(gaps[j])>=u-l and good(l,j+1) and good(j+1,u)
    assert good(0,a//2)
    while len(xs)>2:
        b=len(xs);m=hi-lo+1;t=trim(b,2)
        j=t+int(np.argmax(np.diff(xs[t:b-t])-1));k=j+1
        c0=int(xs[j])-lo+1;c1=int(xs[j+1])-lo
        c=max((c0,c1),key=lambda c:abs(k*m-b*c));v=k*m-b*c
        q,p=(Q(k,b),Q(c,m)) if v>0 else (Q(b-k,b),Q(m-c,m))
        assert q>=Q(1,100) and q-p>=Q(b,74*m)
        if v>0:xs,hi=xs[:k],lo+c-1
        else:xs,lo=xs[k:],lo+c
        steps+=1
    assert steps<=Q(75)/alpha
    print('large seed after half-entry: balanced steps, terminal a,M',steps,len(xs),hi-lo+1)
    # Double-failure shifted root: the central gap itself gives a productive
    # cut into R, without paying the former root median fault.
    z=y+400000;n=31381519426;t=trim(a,2)
    j=t+int(np.argmax(np.diff(z[t:a-t])-1));k=j+1
    c0=int(z[j]);c1=int(z[j+1])-1
    c=max((c0,c1),key=lambda c:abs(k*n-a*c));v=k*n-a*c
    assert (k,c,v)==(2044781,15298590209,1396565446170)
    assert Q(k,a)>=Q(1,100) and Q(v,a*n)>=Q(a,74*n)
    assert good(0,k)
    print('shifted double failure: productive central gap entry q,p,d',Q(k,a),Q(c,n),Q(v,a*n))


if __name__=='__main__':
    import sys
    reachable_obstruction();small();model_examples()
    for d in (2,3,4,6,8,10,12,16):family(d)
    if '--large' in sys.argv:large()
