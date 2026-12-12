"""Exact finite branch checks for Erdős #142 U4; NumPy only for --large."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations


def sig(N, axes, x):
    return tuple((r*x % N) % 2 for r in axes)


def free(N, A):
    return all((x+z)*pow(2,-1,N)%N not in A for x,z in combinations(A,2))


def rows(N,K,A,axes,r,H):
    ax=axes if r in axes else axes+(r,)
    for j in range(1,N+1):
        for forward in (True,False):
            I={x for x in K if (r*x%N<j)==forward}
            C=I&A
            d=Q(len(C),len(A))-Q(len(I),len(K))
            labels=Counter(sig(N,ax,x) for x in C)
            heavy=bool(labels) and H*max(labels.values())>=len(C)
            yield j,forward,I,C,d,ax,heavy,len(labels)


def gap_profile(K,A,H):
    # Old axis 1; rank gaps in the actual carrier, not ambient distances.
    rank={x:i for i,x in enumerate(sorted(K))}
    xs=sorted(A)
    gaps=[rank[z]-rank[x]-1 for x,z in zip(xs,xs[1:])]
    return all(18*H*max(gaps[i:i+b-1])>=b
               for b in range(H+1,len(A)+1)
               for i in range(len(A)-b+1))


def block_heavy(N,A,axes,H):
    labs=[sig(N,axes,x) for x in sorted(A)]
    if len(set(labs))<=H: return True
    return all(H*max(Counter(labs[i:i+b]).values())>=b
               for b in range(H+1,len(A)+1)
               for i in range(len(A)-b+1))

def cert(N,K,A,axes,H):
    return block_heavy(N,A,axes,H) and gap_profile(K,A,H)


def ledger(N,K,A,axes,r,H):
    V=B=C=Q(0)
    best=Q(0); good=[]
    for j,f,I,D,d,ax,heavy,l in rows(N,K,A,axes,r,H):
        if d<=0: continue
        V+=d/N
        if not heavy: B+=d/N
        elif len(D)>H and not cert(N,I,D,ax,H): C+=d/N
        else:
            best=max(best,d); good.append((j,f,I,D,d,ax))
    assert V-B-C<=best
    return V,B,C,best,good


def residual(N,K,A,axes,r,H=2):
    ax=axes if r in axes else axes+(r,)
    labels={x:sig(N,ax,x) for x in A}
    E={c:Q(0) for c in set(labels.values())}
    V=Q(0)
    for j,f,I,D,d,_,_,l in rows(N,K,A,axes,r,H):
        V+=max(Q(0),d)/N
        if l>H:
            for c in E:
                E[c]+=max(0,Q(H*sum(labels[x]!=c for x in D),(H-1)*len(A))-Q(len(I),len(K)))/N
    return V,min(E.values())


def old_rows(N,K,A,axes,H):
    # Distinct old-axis cuts; skip ambient thresholds with identical carrier sets.
    ks=sorted(K); a=len(A); m=len(K); c=0; best=None
    for i,x in enumerate(ks,1):
        c+=x in A
        d=Q(c,a)-Q(i,m)
        if d and (best is None or abs(d)>best[0]): best=(abs(d),i,d>0,x+1)
    assert best is not None
    d,i,f,j=best; I=set(ks[:i] if f else ks[i:]); D=A&I
    l=len({sig(N,axes,x) for x in D})
    yield j,f,I,D,d,axes,True,l


def follow(N,K,A,axes,H):
    assert cert(N,K,A,axes,H)
    path=[]
    while len(A)>H:
        m,a=len(K),len(A)
        # Any maximum surplus old-axis cut is now safe; rational stronger threshold.
        j,f,I,D,d,ax,heavy,l=max((row for row in old_rows(N,K,A,axes,H)),key=lambda row:row[4])
        assert d>=Q(a,36*H*m) and heavy and len(I)<m
        assert cert(N,I,D,ax,H)
        path.append((m,a,len(I),len(D),d))
        K,A=I,D
    return path


def examples():
    N,K,A,axes,H=9,set(range(1,5)),{1,2,4},(1,),2
    vals=[residual(N,K,A,axes,r) for r in range(1,N)]
    # Exact pi enclosure to decide E*>alpha/(12*pi*H).
    F=[r for r,(v,e) in enumerate(vals,1) if e>Q(len(A),len(K))*Q(10000000,12*H*31415926)]
    assert F==[3,4,5,6]
    assert all(e<=Q(len(A),len(K))*Q(10000000,12*H*31415927) for r,(v,e) in enumerate(vals,1) if r not in F)
    print('Z9 residual units 1/108:',[(v*108,e*108) for v,e in vals], 'F=',F)
    # cos(8pi/9) and cos(16pi/9) sum formula: r=4 or 5,
    # 2cos(8pi/9)+cos(16pi/9) < 0 since cos(pi/9)>1/2 and cos<=1.
    assert Q(15,108)>Q(1,8)
    print('Z9 terminal',follow(N,K,A,axes,H))
    N,K,A=17,set(range(1,9)),{1,3,6,7}
    assert free(N,A)
    I={x for x in K if 8*x%N<15}
    ax=(1,8)
    assert (len(I),len(A&I))==(6,4)
    assert all(2*e>v for v,e in (residual(N,I,A,ax,r) for r in range(1,N)))
    assert not cert(N,I,A,ax,2)
    assert Q(2,4)-Q(2,6)==Q(1,6)
    print('Z17 blocked child terminal at r=1,j=4; ledger',ledger(N,I,A,ax,1,2)[:4])
    vals=[ledger(N,I,A,ax,r,2) for r in range(1,N)]
    V,B,C=[sum(x[i] for x in vals)/N for i in range(3)]
    print("Z17 joint",V,B,C,V-B-C)
    assert V-B-C>=Q(len(A),72*len(I))
    child={x for x in I if 8*x%N<9}; D=A&child
    assert len(D)==3 and cert(N,child,D,ax,2)
    print("Z17 nonterminal escape",follow(N,child,D,ax,2))
    N,K,A=17,set(range(1,9)),{1,2,4,8}
    assert free(N,A)
    I={x for x in K if 3*x%N>=2}; ax=(1,3)
    assert len({sig(N,ax,x) for x in A})==3 and cert(N,I,A,ax,2)
    print("strictly weaker than support cap",follow(N,I,A,ax,2))
    N,K,A=17,set(range(1,9)),{2,4,5,7}
    assert free(N,A)
    assert all(d<=0 for j,f,I,D,d,*_ in rows(N,K,A,(1,),1,2) if len(D)<=2)
    print('Z17 new example: old axis has no terminal surplus; old-axis branch',follow(N,K,A,(1,),2))
    # Unbounded-size positive example: ternary digits 0,1, translated to [1,n].
    for k in range(3,9):
        A={1+sum(3**i for i in range(k) if mask>>i&1) for mask in range(2**k)}
        n=max(A); K=set(range(1,n+1)); N=2*n+1
        assert free(N,A)
        p=follow(N,K,A,(1,),2)
        print('ternary',k,'a',len(A),'steps',len(p),'first',p[0])


def exhaustive():
    roots=terminal=children=blocked=0
    for n in range(3,11):
        N=2*n+1; K=set(range(1,n+1))
        for a in range(3,n+1):
            for tup in combinations(K,a):
                A=set(tup)
                if not free(N,A): continue
                roots+=1
                for H in range(2,a):
                    ax=(1,)
                    assert cert(N,K,A,ax,H)
                    follow(N,K,A,ax,H)
                    if a<=2*H-1 and Q(a,n)<=Q(4,5):
                        terminal+=1
                        assert any(d>=Q(a,36*H*n) and len(D)<=H for j,f,I,D,d,*_ in rows(N,K,A,ax,1,H))
                    for r in range(1,N):
                        V,B,C,best,good=ledger(N,K,A,ax,r,H)
                        if V-B-C>=Q(a,36*H*n):
                            assert best>=Q(a,36*H*n)
                        for j,f,I,D,d,ax2,heavy,l in rows(N,K,A,ax,r,H):
                            if d<Q(a,36*H*n) or not heavy or len(D)<=H: continue
                            children+=1
                            if not cert(N,I,D,ax2,H): blocked+=1
                            else: follow(N,I,D,ax2,H)
    print('roots',roots,'terminal tests',terminal,'nonterminal admissible children',children,'certificate failures',blocked)

def large_gap_counterexample():
    import numpy as np
    x=np.array([0],dtype=np.int64)
    for i in range(22): x=np.concatenate((x,x+3**i))
    N=3**22; r=19612169989
    assert r%3!=0
    # Modular multiplication in two pieces, each intermediate fits int64.
    y=((x%100000)*r%N+((x//100000)*r%N)*100000)%N
    y.sort()
    g=int(np.diff(y).max())-1
    assert len(y)==2**22 and g==104361 and 36*g<len(y)
    print('large gap counterexample',N,len(y),g)

if __name__=='__main__':
    import sys
    examples(); exhaustive()
    if '--large' in sys.argv: large_gap_counterexample()
