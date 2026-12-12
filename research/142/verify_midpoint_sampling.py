"""Exact finite checks for midpoint-closure sampling and singleton exposure (#142)."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd
from random import Random
from collections import defaultdict
from verify_spectral_debt import free, graph, bounds


def exposure(N,x):
    assert 0<x<N
    g=gcd(N,x); n=N//g; r=(-pow(x//g,-1,n))%n
    def score(t):return r*t%N-N*(n*t%N)
    assert score(x)==N-g
    assert all(score(t)<score(x) for t in range(N) if t!=x)
    return r,n,score


def closure(N,K,B):
    inv=pow(2,-1,N)
    return B|{(x+z)*inv%N for x,z in combinations(B,2) if (x+z)*inv%N in K}


def sampling(N,K,A,w,R,U,tau,L=Q(1)):
    xs,E=graph(N,K,A);a=len(A);M=len(K)
    norm=sum(x*x for x in w);Z=sum(w[i]*w[j] for i,j,m in E); assert Z>0
    assert R==Q(Z,norm) and U>=R
    mids=defaultdict(list)
    for i,j,m in E:
        if i<j:mids[m].append((i,j))
    V=1+(a-1)*tau
    for m,es in mids.items():
        verts={i for e in es for i in e};k=len(es)
        assert len(verts)==2*k and m not in A
        h=Q(sum(w[i]**2 for i in verts),norm)
        V+=1-(1-tau*tau)**k+h*tau*(1-tau)*(1-tau*tau)**(k-1)
    E_e=E_t=E_tp=E_score=Q(0);best=None;best_score=Q(-1)
    for mask in range(1<<a):
        inds={i for i in range(a) if mask>>i&1};B={xs[i] for i in inds};I=closure(N,K,B)
        prob=tau**len(B)*(1-tau)**(a-len(B));t=Q(sum(w[i]**2 for i in inds),norm)
        e=Q(sum(w[i]*w[j] for i,j,m in E if i in inds and j in inds),Z)
        p=Q(len(I),M)
        score=(L+Q(U,M))*R/U*e-Q(U,M)*t-L*t*p
        E_e+=prob*e; E_t+=prob*t; E_tp+=prob*t*p; E_score+=prob*score
        if score>best_score:best_score=score;best=(B,I,e,t,p)
        assert I&A==B
    assert E_e==tau*tau and E_t==tau and E_tp==tau*V/M
    cert=(L+Q(U,M))*R/U*tau-Q(U,M)-L*V/M
    assert E_score==tau*cert
    if cert>0:
        assert best_score>0
        B,I,e,t,p=best;s=R/U*e/t
        assert s>p and Q(U,M)*(1-s)<L*(s-p) and len(I)<M
        assert len(graph(N,I,B)[1])>0
    return V,cert,best


def examples():
    a=8;A={2**i for i in range(1,a+1)};N=521;K=closure(N,set(range(1,257)),A)
    assert free(N,A) and len(K)==36
    V,cert,best=sampling(N,K,A,[1]*a,Q(7),Q(7),Q(1,2))
    assert V==Q(53,4) and cert>0
    print('unique-midpoint clique: M,a,V,certificate',len(K),a,V,cert,'selected size',len(best[1]))
    # Ternary clique: every ordinary interval site is a midpoint or endpoint.
    for d in range(2,9):
        a=2**d;M=3**d;tau=Q(1,2);V=1+(a-1)*tau
        from math import comb
        for k in range(1,d+1):
            count=comb(d,k)*2**(d-k);mult=2**(k-1);h=Q(2**k,a)
            V+=count*(1-(1-tau*tau)**mult+h*tau*(1-tau)*(1-tau*tau)**(mult-1))
        assert V<=M
        sig=Q(a-1,M);s=Q(a//2-1,a-1);p=Q(1,3)
        if d>=4:assert sig*(1-s)<=s-p
        print('ternary d',d,'V/M',float(V/M),'digit-cut s,p',s,p)
        if d<=3:
            A={1+2*sum(3**j for j in range(d) if m>>j&1) for m in range(a)};N=2*M+1;K=set(range(1,M+1))
            assert free(N,A) and closure(N,K,A)==K
            assert sampling(N,K,A,[1]*a,Q(a-1),Q(a-1),tau)[0]==V
            assert len(A&set(range(1,3**(d-1)+1)))==a//2


def run():
    rows=nonunit=0
    for N in range(3,102,2):
        for x in range(1,N):
            exposure(N,x);rows+=1;nonunit+=gcd(N,x)>1
    print('singleton exposure rows, nonunit',rows,nonunit)
    rng=Random(142);rows=passing=0
    for _ in range(250):
        n=rng.randint(4,18);N=2*n+1;K=set(range(1,n+1));A=set()
        for x in rng.sample(sorted(K),n):
            if rng.randrange(2) and free(N,A|{x}):A.add(x)
        if len(A)<2:continue
        r=rng.randrange(1,N);h=max(r*x%N for x in A)+1;K={x for x in K if r*x%N<h}
        xs,E=graph(N,K,A)
        if not E:continue
        w,R,U=bounds(len(A),E,5);U=min(U,len(A)-1,len(K)-len(A))
        tau=rng.choice([Q(1,3),Q(1,2),Q(2,3)])
        _,cert,_=sampling(N,K,A,w,R,U,tau);rows+=1;passing+=cert>0
    print('sampling identity and exact selector rows, passing',rows,passing)

def partition_score(N,K,A,w,R,U,blocks,L=Q(1)):
    xs,E=graph(N,K,A);norm=sum(x*x for x in w);Z=sum(w[i]*w[j] for i,j,m in E)
    assert set.union(*blocks)==A and sum(map(len,blocks))==len(A) and Z
    W=V=total=Q(0);best=Q(-1)
    for B in blocks:
        I=closure(N,K,B);t=Q(sum(w[i]**2 for i,x in enumerate(xs) if x in B),norm)
        e=Q(sum(w[i]*w[j] for i,j,m in E if xs[i] in B and xs[j] in B),Z);p=Q(len(I),len(K))
        W+=e;V+=t*len(I)
        score=(L+Q(U,len(K)))*R/U*e-Q(U,len(K))*t-L*t*p
        total+=score;best=max(best,score)
        if score>0:
            s=R/U*e/t;assert s>p and Q(U,len(K))*(1-s)<L*(s-p)
    assert total==(L+Q(U,len(K)))*R/U*W-Q(U,len(K))-L*V/len(K)
    if total>0:assert best>0
    return total,W,V


def correlated():
    # Two blocks defined by the highest ternary digit, not independent endpoints.
    for d in (4,5,6):
        M=3**d;N=2*M+1;a=2**d;K=set(range(1,M+1))
        A={1+2*sum(3**j for j in range(d) if m>>j&1) for m in range(a)}
        B={x for x in A if x<=M//3};blocks=[B,A-B]
        score,W,V=partition_score(N,K,A,[1]*a,Q(a-1),Q(a-1),blocks)
        assert score>0 and W==Q(a//2-1,a-1) and V==Q(M,3)
        assert sum(len(closure(N,K,C)) for C in blocks)==2*M//3
        print('correlated ternary partition d, W, V/M, score',d,W,V/M,score)
    rng=Random(3142);rows=passed=0
    for _ in range(200):
        n=rng.randint(4,18);N=2*n+1;K=set(range(1,n+1));A=set()
        for x in rng.sample(sorted(K),n):
            if rng.randrange(2) and free(N,A|{x}):A.add(x)
        if len(A)<2:continue
        xs,E=graph(N,K,A)
        if not E:continue
        w,R,U=bounds(len(A),E,5);U=min(U,len(A)-1,len(K)-len(A))
        groups=defaultdict(set)
        for x in A:groups[rng.randrange(2,5)].add(x)
        blocks=list(groups.values())
        score,_,_=partition_score(N,K,A,w,R,U,blocks);rows+=1;passed+=score>0
    print('correlated partition rows, passing',rows,passed)

if __name__=='__main__':examples();run();correlated()
