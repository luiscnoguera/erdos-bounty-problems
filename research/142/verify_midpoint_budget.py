"""Exact finite tests of actual midpoint-graph reserve, #142 k=3."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

def free(N,A):
    inv=pow(2,-1,N)
    return all((x+z)*inv%N not in A for x,z in combinations(A,2))

def edges(N,K,A):
    inv=pow(2,-1,N)
    return [(x,z,(x+z)*inv%N) for x in A for z in A if x!=z and (x+z)*inv%N in K]

def reserve(N,K,A):return Q(len(edges(N,K,A)),len(A)*len(K))

def ledger(N,K,A,r,check=False):
    E=edges(N,K,A);a,m=len(A),len(K);g=Q(len(E),a*a);s=Q(len(E),a*m)
    assert E
    y={x:r*x%N for x in K}; V=L=W=VB=LB=Q(0); best=None;score=Q(-2); balanced=[]
    for j in range(1,N+1):
        P={x for x in K if y[x]<j}
        for I in (P,K-P):
            q,p=Q(len(A&I),a),Q(len(I),m)
            f=Q(sum(x in I and z in I for x,z,w in E),len(E))
            e=Q(sum(x in I and z in I and w in I for x,z,w in E),len(E))
            W+=f-e
            if q:
                assert e/(p*q)==reserve(N,I,A&I)/s if check else True
            if q<=p:continue
            l=max(Q(0),q*q-e)/q
            V+=q-p;L+=l
            v=q-p-l
            if q>=Q(1,3):VB+=q-p;LB+=l;balanced.append((v,I,q,p,e))
            if v>score:score=v;best=(I,q,p,e)
    V/=N;L/=N;W/=N;VB/=N;LB/=N
    # Exact integrated midpoint protrusion, including the fixed lift wrap.
    protr=sum(max(0,y[w]-max(y[x],y[z]))+max(0,min(y[x],y[z])-y[w]) for x,z,w in E)
    assert W==Q(protr,N*len(E))
    for x,z,w in E:
        v=max(0,y[w]-max(y[x],y[z]))+max(0,min(y[x],y[z])-y[w])
        assert 2*v==(N-abs(y[x]-y[z]))*((y[x]+y[z])%2)
    if V and 2*L<=V:
        I,q,p,e=best;assert score>=V/2 and q-p>=V/2 and e/q-p>=V/2
        assert reserve(N,I,A&I)>=s*(1+V/2)
        assert 1/s-1/reserve(N,I,A&I)>=V/(2*s+s*V)
    # Parent-only sufficient bound, from total variation and protrusion.
    if V and 1-g+W<=V*V/16:
        assert 2*L<=V
    if VB-LB>=s/26:
        v,I,q,p,e=max(balanced,key=lambda z:z[0]);assert v>=s/26 and q>=Q(1,3)
        assert 1/s-1/reserve(N,I,A&I)>=Q(1,27)
    return V,L,W,best,VB-LB

def examples():
    # Product of CRT digit pairs: every midpoint survives, but all A labels
    # are distinct once all coordinate restrictions have been imposed.
    primes=(7,11,13,17);N=prod(primes);K=set(range(1,N));axes=[1]
    A={x for x in K if all(x%p in (1,2) for p in primes)}
    a=len(A);assert a==16 and free(N,A)
    out=[]
    for p in primes:
        r=N//p;j=(p+3)//2+1
        I={x for x in K if r*x%N<r*j};axes.append(r)
        assert A<=I and len(edges(N,I,A))==a*(a-1)
        assert len(I)<len(K);out.append((len(K),len(I),reserve(N,I,A)))
        K=I
    assert len({tuple(r*x%N%2 for r in axes) for x in A})==a
    assert reserve(N,K,A)==Q(a-1,len(K))
    print('CRT q=1, full midpoint survival, distinct signatures:',out)
    # A productive, q=1 cut can still lose a large fraction of actual edges.
    N=13;K=set(range(1,7));A={1,2,5,6};r=3;I={x for x in K if r*x%N<10}
    assert free(N,A) and I=={1,2,3,5,6} and A<=I
    s,t=reserve(N,K,A),reserve(N,I,A)
    assert (s,t)==(Q(1,6),Q(1,10)) and 1/t-1/s==4
    print('loss despite q=1 and density gain: s, s_new, reciprocal debt',s,t,1/t-1/s)
    for r0 in range(1,N):
        V,L,W,best,BS=ledger(N,I,A,r0,True)
        assert L==5*V>0 and BS<t/26
    # A density-losing preparation recovers the reserve without recovering all A.
    J={1,2,3,5};assert reserve(N,J,A&J)==s and Q(len(A&J),len(J))<Q(len(A),len(I))
    # Example in which all endpoint compatibility is destroyed, not terminal for H=2.
    # The zero-reserve example is constructed with a smaller CRT product.
    N=77;K={x for x in range(1,N) if all(1<=x%p<=(p+3)//2 for p in (7,11))}
    A={x for x in K if all(x%p in (1,2) for p in (7,11))}
    assert free(N,A) and len(A)==4 and len(edges(N,K,A))==12
    for p in (7,11):K={x for x in K if x%p<=2}
    assert K==A and not edges(N,K,A)
    print('zero reserve with 4 AP-free points, no terminal at H=2')

def small():
    states=freqs=passes=strong=balanced_passes=0;example=None
    for n in range(3,10):
        N=2*n+1;K0=set(range(1,n+1))
        for a in range(3,n+1):
            for tup in combinations(sorted(K0),a):
                A=set(tup)
                if not free(N,A):continue
                # Include a noninterval descendant retaining all A, if possible.
                carriers={frozenset(K0)}
                for r in range(2,N):
                    j=max(r*x%N for x in A)+1
                    I={x for x in K0 if r*x%N<j}
                    if A<=I:carriers.add(frozenset(I))
                for K in carriers:
                    if not edges(N,K,A):continue
                    states+=1
                    # Balanced split witness via exact average over all splits.
                    E=edges(N,K,A);b=a//2;d=a-b
                    if a<=6:
                        vals=[]
                        for B in combinations(sorted(A),b):
                            B=set(B);D=A-B;vals.append(sum(x in B and z in D for x,z,w in E))
                        assert Q(sum(vals),len(vals))==Q(len(E)*b*d,a*(a-1))
                    for r in range(1,N):
                        V,L,W,best,BS=ledger(N,K,A,r,True);freqs+=1
                        balanced_passes+=BS>=reserve(N,K,A)/26
                        if V and 2*L<=V:
                            passes+=1
                            if example is None and len(K)>len(A) and len(best[0]&A)>2:
                                example=(N,sorted(K),sorted(A),r,V,L,sorted(best[0]),best[1:])
                        g=Q(len(E),a*a)
                        strong+=bool(V and 1-g+W<=V*V/16)
    print('states, frequencies, ledger passes, coarse passes, balanced passes',states,freqs,passes,strong,balanced_passes)
    print('nonterminal passing example',example)

if __name__=='__main__':examples();small()
