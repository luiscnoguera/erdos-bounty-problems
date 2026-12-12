"""Exact finite checks for #142 U4. Run with --large for the 2^22 example."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from verify_branch import cert, free, sig


def defects(K,A,axes,N,H):
    xs=sorted(A); rank={x:i for i,x in enumerate(sorted(K))}
    gaps=[rank[y]-rank[x]-1 for x,y in zip(xs,xs[1:])]
    labels=[sig(N,axes,x) for x in xs]
    out=[]
    for i in range(len(xs)):
        for j in range(i+H,len(xs)):
            b=j-i+1
            g=18*H*max(gaps[i:j])<b
            h=H*max(Counter(labels[i:j+1]).values())<b
            if g or h: out.append((i,j-1,g,h)) # edges, inclusive
    return out


def stab(D):
    cuts=[]; witnesses=[]
    for l,r,g,h in sorted(D,key=lambda z:(z[1],z[0])):
        if not cuts or cuts[-1]<l:
            cuts.append(r); witnesses.append((l,r,g,h))
    assert all(any(l<=c<=r for c in cuts) for l,r,*_ in D)
    assert all(x[1]<y[0] for x,y in zip(witnesses,witnesses[1:]))
    return cuts


def cells(K,A,cuts):
    xs=sorted(A); ends=[xs[c] for c in cuts]
    parts=[set() for _ in range(len(ends)+1)]
    from bisect import bisect_left
    for x in K: parts[bisect_left(ends,x)].add(x)
    return parts


def median(K,A):
    ks=sorted(K); xs=sorted(A); b=len(xs); k=b//2
    from bisect import bisect_right
    opts=[bisect_right(ks,xs[k-1]),bisect_right(ks,xs[k]-1)]
    c=max(opts,key=lambda c:abs(k*len(K)-b*c))
    v=k*len(K)-b*c
    return set(ks[:c]),set(ks[c:]),v


def median_certificate(N,K,A,axes,H):
    if len(A)<=H: return True
    if H*max(Counter(sig(N,axes,x) for x in A).values())<len(A): return False
    I,J,v=median(K,A)
    return (36*H*abs(v)>=len(A)**2 and
            all(median_certificate(N,X,A&X,axes,H) for X in (I,J)))


def check_entry(N,K,A,axes,H):
    D=defects(K,A,axes,N,H); cuts=stab(D); parts=cells(K,A,cuts)
    assert all(cert(N,I,A&I,axes,H) for I in parts)
    assert (not D)==cert(N,K,A,axes,H)
    q=lambda I:Q(len(A&I),len(A)); p=lambda I:Q(len(I),len(K))
    best=max(parts,key=lambda I:q(I)/p(I))
    assert q(best)>=p(best)
    # epsilon=1/2: retained cell and density-loss bounds on the same cell.
    good=[I for I in parts if q(I)>=Q(1,2*len(parts))]
    best=max(good,key=lambda I:q(I)/p(I))
    assert q(best)/p(best)>=Q(1,2)
    return len(cuts),median_certificate(N,K,A,axes,H)


def small():
    roots=rows=median_bad=signature_defect=0
    for n in range(3,10):
        N=2*n+1; K=set(range(1,n+1))
        for a in range(3,n+1):
            for tup in combinations(K,a):
                A=set(tup)
                if not free(N,A): continue
                roots+=1
                for H in range(2,a):
                    _,ok=check_entry(N,K,A,(1,),H); rows+=1; median_bad+=not ok
                    for r in range(1,N):
                        # Full carrier, unrestricted prospective new axis (convex product).
                        ax=(1,) if r==1 else (1,r)
                        if H*max(Counter(sig(N,ax,x) for x in A).values())<a: continue
                        t,ok=check_entry(N,K,A,ax,H); rows+=1; median_bad+=not ok
                        signature_defect+=any(h for _,_,_,h in defects(K,A,ax,N,H))
    K=set(range(1,9)); A={2,4,5,7}
    assert free(17,A) and cert(17,K,A,(1,),2) and not median_certificate(17,K,A,(1,),2)
    K={1,3,5,6,7,8}; A={1,3,6,7}; ax=(1,8)
    assert free(17,A) and not cert(17,K,A,ax,2)
    assert check_entry(17,K,A,ax,2)[0]==1
    # Passing the first median margin does not imply inheritance.
    K=set(range(1,14)); A={2,3,6,8,11,12}
    assert free(27,A)
    I,J,v=median(K,A)
    assert v==3 and 72*abs(v)>=len(A)**2 and I==set(range(1,7))
    assert median(I,A&I)[2]==0
    print('small roots',roots,'state/H checks',rows,'median failures',median_bad,'signature-defective rows',signature_defect)


def large():
    import numpy as np
    P=3**22; r=19612169989; H=2
    x=np.array([0],dtype=np.int64)
    for i in range(22): x=np.concatenate((x,x+3**i))
    y=((x%100000)*r%P+((x//100000)*r%P)*100000)%P+1
    y.sort(); a=len(y); assert a==2**22 and r%3!=0
    gaps=np.diff(y)-1; assert int(gaps.max())==104361 and 36*int(gaps.max())<a
    # Max-gap tree equivalence; blocks <=36 pass from parity + midpoint.
    def gap_good(l,u):
        if u-l<=36:return True
        j=l+int(np.argmax(gaps[l:u-1]))
        return 36*int(gaps[j])>=u-l and gap_good(l,j+1) and gap_good(j+1,u)
    assert gap_good(0,a//2) and gap_good(a//2,a)
    # Thus the full defect family is nonempty and stabbed by the median edge.
    t=int(y[a//2-1]); assert t==15690359242
    q=Q(1,2);p=Q(t,P);d=q-p
    assert d>=Q(a,72*P)
    print('large tau=1; entry q,p,d,alpha ratio',q,p,d,q/p)
    # Entire fixed median tree, including the losing child at every node.
    l=np.array([0]);u=np.array([a]);L=np.array([1]);U=np.array([P]);total=0
    while len(l):
        b=u-l;m=U-L+1;k=l+b//2
        t0=y[k-1];t1=y[k]-1
        v0=(k-l)*m-b*(t0-L+1);v1=(k-l)*m-b*(t1-L+1)
        # Avoid multiplying abs(v) by 72: compare to the integer ceiling.
        assert a*P<2**63 and a*a+71<2**63
        t=np.where(abs(v1)>abs(v0),t1,t0);v=np.where(abs(v1)>abs(v0),v1,v0)
        assert np.all(abs(v)>=(b*b+71)//72)
        total+=len(l)
        l,u,L,U=(np.concatenate((l,k)),np.concatenate((k,u)),np.concatenate((L,t+1)),np.concatenate((t,U)))
        keep=u-l>H;l,u,L,U=l[keep],u[keep],L[keep],U[keep]
    assert total==2097151
    print('large median tree internal nodes',total,'failures 0')
    L,U,l,h=1,P,0,a;steps=0
    while h-l>H:
        b=h-l;m=U-L+1;k=l+b//2
        t=max([int(y[k-1]),int(y[k])-1],key=lambda t:abs((k-l)*m-b*(t-L+1)))
        v=(k-l)*m-b*(t-L+1)
        if v>0:h,U=k,t
        else:l,L=k,t+1
        steps+=1
    assert (steps,h-l,U-L+1)==(21,2,143)
    print('large median branch steps, terminal a,M',steps,h-l,U-L+1)

if __name__=='__main__':
    import sys
    small()
    if '--large' in sys.argv: large()
