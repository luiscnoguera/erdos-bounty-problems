"""Exact midpoint-label optimization and ternary compression (#142)."""
from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict
from random import Random
from math import comb


def optimize(N,K,A,v,U,L=Q(1)):
    M=len(K);b=len(A);norm=sum(w*w for w in v.values());inv=pow(2,-1,N)
    weights=defaultdict(int)
    for x,z in combinations(A,2):
        m=(x+z)*inv%N
        assert m not in A
        if m in K:weights[m]+=2*v[x]*v[z]
    credits={m:(1+L*M/U)*Q(w,norm)-L for m,w in weights.items()}
    chosen={m for m,g in credits.items() if g>0}
    score=sum(credits[m] for m in chosen)-U-L*b
    R=Q(sum(weights[m] for m in chosen),norm);s=R/U;p=Q(b+len(chosen),M)
    assert score==(L+U/M)*M*s-U-L*M*p
    assert all(Q(w,norm)<=1 for w in weights.values())
    if len(weights)<=12:
        # exhaustive check of every subset of actual midpoint labels
        keys=list(weights);best=None
        for mask in range(1<<len(keys)):
            S={keys[j] for j in range(len(keys)) if mask>>j&1}
            q=sum(credits[m] for m in S)-U-L*b
            if best is None or q>best:best=q
        assert best==score
    if score>0:
        assert 0<s<=1 and s>p and Q(U,M)*(1-s)<L*(s-p)
        I=set(A)|chosen
        assert I<=K and len(I)<M
    return score,s,p,len(chosen),len(weights)


def ternary(d):
    b=2**d;M=3**d;U=b-1;h=(5*d+11)//12
    kept=sum(comb(d,k)*2**(d-k) for k in range(h,d+1))
    # each label has ordered pair multiplicity 2^k; total retained Rayleigh fraction
    e=Q(sum(comb(d,k) for k in range(h,d+1)),b-1)
    p=Q(b+kept,M)
    return h,p,e


def run():
    rng=Random(142);rows=passed=exhaustive=0
    for _ in range(260):
        n=rng.randrange(6,24);N=2*n+1;K=set(range(1,n+1));A=[];inv=pow(2,-1,N)
        for x in rng.sample(sorted(K),n):
            C=A+[x]
            if all((u+v)*inv%N not in C for u,v in combinations(C,2)):A.append(x)
            if len(A)>=8:break
        if len(A)<2:continue
        v={x:rng.randrange(1,6) for x in A};U=Q(len(A)-1)
        if not any((u+z)*inv%N in K for u,z in combinations(A,2)):continue
        score,s,p,k,m=optimize(N,K,A,v,U);rows+=1;passed+=score>0;exhaustive+=m<=12
    print('weighted label rows, passing, exhaustive',rows,passed,exhaustive)
    clique_rows=clique_pass=clique_exhaustive=0
    for _ in range(200):
        n=rng.randrange(12,50);N=2*n+1;A=[]
        for x in rng.sample(list(range(1,n+1,2)),(n+1)//2):
            C=A+[x]
            if all((u+v)//2 not in C for u,v in combinations(C,2)):A.append(x)
            if len(A)>=10:break
        if len(A)<2:continue
        K=set(A)|{(x+z)//2 for x,z in combinations(A,2)}
        score,s,p,k,m=optimize(N,K,A,{x:1 for x in A},Q(len(A)-1))
        clique_rows+=1;clique_pass+=score>0;clique_exhaustive+=m<=12
    print('closed clique rows, passing, exhaustive',clique_rows,clique_pass,clique_exhaustive)
    assert 7**12*2**5<6**12*3**5 and 5**12*3**5<6**12*2**5
    for d in (8,16,32,64,128,256):
        h,p,e=ternary(d);sig=Q(2**d-1,3**d)
        passed=sig*(1-e)<e-p
        print('ternary d, k_min, volume, retention, price-one',d,h,float(p),float(e),passed)
        if d>=32:assert passed
        if d>=128:assert e>Q(1,2) and p<Q(1,2)
    # Exact finite realization of the full A-preserving selector at d=8.
    d=8;b=2**d;M=3**d;N=2*M+1
    A=[1+2*sum(3**j for j in range(d) if i>>j&1) for i in range(b)]
    score,s,p,k,m=optimize(N,set(range(1,M+1)),A,{x:1 for x in A},Q(b-1))
    assert score>0 and m==M-b
    print('actual optimized d=8: kept midpoint labels, s,p',k,s,p)


if __name__=='__main__':run()
