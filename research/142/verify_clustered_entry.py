"""Finite checks for clustered entry, median faults and transfers in #142."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd
from verify_branch import cert, free, sig
from verify_entry import defects, stab, cells, median


def heavy(N,A,axes,H):
    return not A or H*max(Counter(sig(N,axes,x) for x in A).values())>=len(A)


def grid(N,K,A,axes,H,m,D):
    a=len(A); L=(a+m-1)//m
    b,r=divmod(a,m); sizes=[b+1]*r+[b]*(m-r)
    ends=[]; z=0
    for s in sizes[:-1]: z+=s; ends.append(z-1)
    parts=cells(K,A,ends)
    marks=[stab([d for d in D if d[1]-d[0]+2<=L and d[j]]) for j in (2,3)]
    zones=[{i for e in S for i in range(max(0,e-L+1),min(a,e+L+1))} for S in marks]
    zone=zones[0]|zones[1]; clean=[]; eta=0; lo=0
    label_count=max(Counter(sig(N,axes,x) for x in A).values())
    for I,s in zip(parts,sizes):
        C=A&I; hi=lo+s
        assert len(C)==s
        ok=not any(lo<=e<hi-1 for S in marks for e in S)
        if not ok: assert set(range(lo,hi))<=zone
        pref={x for x in A if x<=max(I)}; suff={x for x in A if x>=min(I)}
        access=heavy(N,pref,axes,H) or heavy(N,suff,axes,H)
        if s<=H*label_count-a: assert access
        if ok:
            assert cert(N,I,C,axes,H)
            if access: clean.append(I)
            else: eta+=s
        lo=hi
    gamma=1-Q(len(zone)+eta,a)
    if gamma>0:
        assert clean
        I=max(clean,key=lambda I:Q(len(A&I),len(I)))
        q=Q(len(A&I),a); p=Q(len(I),len(K))
        assert q>=Q(1,2*m) and q/p>=gamma and p>=Q(a,len(K))*q
    return gamma>0


def fault_depth(N,K,A,axes,H):
    if len(A)<=H:return 0,True
    I,J,v=median(K,A)
    f,h=fault_depth(N,I,A&I,axes,H); g,i=fault_depth(N,J,A&J,axes,H)
    return int(36*H*abs(v)<len(A)**2)+max(f,g),h and i and heavy(N,A,axes,H)


def check_branch(N,K,A,axes,H):
    F,ok=fault_depth(N,K,A,axes,H)
    if not ok:return False
    alpha=Q(len(A),len(K)); good=bad=0
    while len(A)>H:
        b=len(A);m=len(K); I,J,v=median(K,A); C=I if v>=0 else J; B=A&C
        q=Q(len(B),b);p=Q(len(C),m)
        assert q>=Q(1,3) and q>=p and heavy(N,B,axes,H)
        if 36*H*abs(v)>=b*b:
            assert 1/Q(b,m)-1/Q(len(B),len(C))>=Q(1,36*H+1)
            good+=1
        else:bad+=1
        K,A=C,B
    assert good<=Q(36*H+1)/alpha and bad<=F
    return True


def small():
    states=grids=success=branches=0
    for n in range(3,10):
        N=2*n+1; K=set(range(1,n+1))
        for b in range(3,n+1):
            for t in combinations(K,b):
                A=set(t)
                if not free(N,A):continue
                for H in range(2,b):
                    for r in range(1,N):
                        axes=(1,) if r==1 else (1,r)
                        if not heavy(N,A,axes,H):continue
                        D=defects(K,A,axes,N,H);states+=1
                        for m in range(1,b+1):
                            success+=grid(N,K,A,axes,H,m,D);grids+=1
                        branches+=check_branch(N,K,A,axes,H)
    A={3,4,9,10,12,13};K=set(range(1,19));N=37
    assert free(N,A) and fault_depth(N,K,A,(1,),2)==(2,True)
    # Clean terminal cell can still have inaccessible enclosing sides.
    N=11; K=set(range(1,6)); A={1,2,4,5}; ax=(1,5); I={2,3,4}
    assert free(N,A) and heavy(N,A,ax,2) and cert(N,I,A&I,ax,2)
    assert not heavy(N,{1,2,4},ax,2) and not heavy(N,{2,4,5},ax,2)
    print('small states, grids, positive grid certificates, fault-certified branches',states,grids,success,branches)


def k_transfer():
    tested=pairs=0
    for k in (4,5,6):
        ell=k-1
        for n in range(3,9):
            N=2*n+1
            while gcd(N,ell)!=1:N+=2
            K=set(range(1,n+1)); inv=pow(ell,-1,N)
            for mask in range(1,1<<n):
                A={x for x in K if mask>>(x-1)&1}
                if any(all(x+j*d in A for j in range(k)) for x in A for d in range(1,n)):continue
                for r in (1,2,N-1):
                    ax=(1,) if r==1 else (1,r)
                    for t in (N//3,2*N//3,N):
                        I={x for x in K if r*x%N<t}; C=A&I
                        groups={}
                        for x in sorted(C):
                            lab=tuple((s*x%N)%ell for s in ax)
                            groups.setdefault(lab,[]).append(x)
                        tested+=1
                        for xs in groups.values():
                            holes=[]
                            for x,z in zip(xs,xs[1:]):
                                d=(z-x)*inv%N
                                path=[(x+j*d)%N for j in range(k)]
                                assert path==sorted(path) and set(path)<=I and len(set(path))==k
                                missing=set(path[1:-1])-C;assert missing
                                holes.append(min(missing));pairs+=1
                            assert len(set(holes))==len(holes)
    A={1,2,3,8}; assert 1+3==2*2 and {1,2,3}<=A
    assert not any(all(x+j*d in A for j in range(4)) for x in A for d in range(1,8))
    # Without invertibility of ell=3, matching residues do not imply lifted interpolation.
    N=9; K={x for x in range(N) if x<=6 and 2*(2*x%N)==x}
    assert K=={0,6} and all((r*x%N)%3==0 for r in (1,2) for x in K)
    assert not any(all((x+j*d)%N in K for j in range(4)) for x in K for d in range(1,N))
    # Signed sum over all interiors need not be negative for a heavy compatible pair.
    A={1,2,4,8}; assert not any(all(x+j*d in A for j in range(4)) for x in A for d in range(1,8))
    assert Q(1)-2*Q(len(A),12)>0
    print('k-transfer convex rows, adjacent compatible pairs',tested,pairs)


def spectral_examples():
    T={sum(3**i for i in range(3) if u>>i&1) for u in range(8)}
    K=set(range(1,15));A={x+1 for x in T};N=29
    assert free(N,A)
    I=set(range(1,8));J=K-I
    assert len(A&I)==len(A&J)==4 and len(I)==len(J)==7
    assert all(cert(N,X,A&X,(1,),2) for X in (I,J))
    # Nonzero root character by cyclotomic degree: numerator 14*1_A-8*1_K,
    # nonzero polynomial of degree <=14 < deg Phi_29=28.
    assert 14<28 and A!=K
    K1={3*j for j in range(14)};K2={3*j+1 for j in range(20,40)}
    K=K1|K2;A={3*j for j in T}|{3*(20+j)+1 for j in T};N=303;ax=(1,101)
    assert A<=K and free(N,A) and all(cert(N,I,A&I,ax,4) for I in (K1,K2))
    assert {101*x%N for x in K1}=={0} and {101*x%N for x in K2}=={101}
    assert Q(len(A&K1),len(A))-Q(len(K1),len(K))==Q(3,34)
    print('spectral examples: zero between-cell drift; nonterminal local witness erasure with TV=3/34')


def large():
    import numpy as np
    P=3**22;r=19612169989;H=2
    x=np.array([0],dtype=np.int64)
    for i in range(22): x=np.concatenate((x,x+3**i))
    y=((x%100000)*r%P+((x//100000)*r%P)*100000)%P+1+400000
    y.sort();a=len(y);gaps=np.diff(y)-1;t=int(y[a//2-1]);gap=int(gaps[a//2-1]);n=2*t+gap
    assert a==2**22 and n==31381519426 and int(y[-1])<=n and int(gaps.max())==104361
    assert 36*int(gaps.max())<a and 36*gap<a
    # Minimum length of a defective block from maximum-gap tree, using
    # parity midpoint closure to skip nodes of size <=36.
    stack=[(0,a)];bad=[];nodes=0
    while stack:
        l,u=stack.pop();b=u-l
        if b<=36:continue
        j=l+int(np.argmax(gaps[l:u-1]));g=int(gaps[j]);nodes+=1
        if 36*g<b:bad.append((l,u,g,36*g+1))
        stack.extend(((l,j+1),(j+1,u)))
    assert bad==[(0,a,104361,3756997)]
    assert a//2<bad[0][-1]
    q=Q(1,2);p=Q(t,n);assert q>p and q-p<Q(a,72*n)
    print('double failure: n, first short-defect length, gap-tree nodes',n,bad[0][-1],nodes)
    print('entry q,p,d,ratio',q,p,q-p,q/p)
    # Full predetermined median tree and fault depth (all paths).
    l=np.array([0]);u=np.array([a]);L=np.array([1]);U=np.array([n]);cost=np.array([0]);total=failed=F=0
    assert a*n<2**63 and a*a+71<2**63
    while len(l):
        b=u-l;m=U-L+1;k=l+b//2;t0=y[k-1];t1=y[k]-1
        v0=(k-l)*m-b*(t0-L+1);v1=(k-l)*m-b*(t1-L+1)
        sel=abs(v1)>abs(v0);t=np.where(sel,t1,t0);v=np.where(sel,v1,v0)
        faults=abs(v)<(b*b+71)//72;cost+=faults;failed+=int(faults.sum());F=max(F,int(cost.max()));total+=len(l)
        l,u,L,U,cost=(np.concatenate((l,k)),np.concatenate((k,u)),np.concatenate((L,t+1)),np.concatenate((t,U)),np.concatenate((cost,cost)))
        keep=u-l>H;l,u,L,U,cost=l[keep],u[keep],L[keep],U[keep],cost[keep]
    assert (total,failed,F)==(2097151,1,1)
    print('double failure full median tree nodes,faults,fault depth',total,failed,F)
    L,U,l,h=1,n,0,a;steps=0
    while h-l>H:
        b=h-l;m=U-L+1;k=l+b//2
        t=max([int(y[k-1]),int(y[k])-1],key=lambda t:abs((k-l)*m-b*(t-L+1)))
        v=(k-l)*m-b*(t-L+1)
        if v>=0:h,U=k,t
        else:l,L=k,t+1
        steps+=1
    assert (steps,h-l,U-L+1)==(21,2,2917)
    print('fault-tolerant winning branch',steps,h-l,U-L+1)

if __name__=='__main__':
    import sys
    small(); k_transfer(); spectral_examples()
    if '--large' in sys.argv:large()
