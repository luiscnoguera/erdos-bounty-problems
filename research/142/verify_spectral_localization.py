"""Exact finite certificates for #142 spectral rank localization (k=3)."""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import defaultdict
from math import gcd
from verify_spectral_debt import free, graph, bounds


def profile(K,xs,E,w,r,N,b):
    order=sorted(K,key=lambda x:r*x%N)
    assert len({r*x%N for x in K})==len(K)
    rank={x:i for i,x in enumerate(order)}
    Z=sum(w[i]*w[j] for i,j,h in E);norm=sum(t*t for t in w)
    assert Z>0
    spans=[(max(rank[xs[i]],rank[xs[j]],rank[h])-min(rank[xs[i]],rank[xs[j]],rank[h]),w[i]*w[j]) for i,j,h in E]
    F=sum(Q(max(0,b-d)*v,b*Z) for d,v in spans)
    total=Q(0);best=Q(-1);chosen=None
    for shift in range(b):
        cells=defaultdict(set)
        for x in order:cells[(rank[x]+shift)//b].add(x)
        assert sum(map(len,cells.values()))==len(K)
        e_sum=Q(0);t_sum=Q(0)
        for I in cells.values():
            assert len(I)<=b
            assert I=={x for x in K if min(r*z%N for z in I)<=r*x%N<=max(r*z%N for z in I)}
            t=Q(sum(w[i]**2 for i,x in enumerate(xs) if x in I),norm)
            e=Q(sum(w[i]*w[j] for i,j,h in E if xs[i] in I and xs[j] in I and h in I),Z)
            e_sum+=e;t_sum+=t
            if t and e/t>best:best=e/t;chosen=I
        assert t_sum==1;total+=e_sum
    assert total/b==F and best>=F
    return F,best,chosen


def minimum_span(N,K,A,r):
    xs,E=graph(N,K,A);order=sorted(K,key=lambda x:r*x%N)
    rank={x:i for i,x in enumerate(order)}
    d,lo,hi=min((max(t)-min(t),min(t),max(t)) for i,j,h in E for t in [(rank[xs[i]],rank[xs[j]],rank[h])])
    I=set(order[lo:hi+1]);_,E2=graph(N,I,A&I)
    assert len(E2)==2 and len(I)==d+1
    return I,d


def examples():
    # Previous strict-gain obstruction: a neutral smallest-span cell.
    N=19;K=set(range(1,10));A={1,3,7,9}
    I,d=minimum_span(N,K,A,1);assert d==2 and len(I)==3
    print('neutral terminal: M',len(K),'->',len(I),'minimum span',d)
    # A localized clique in a genuinely large carrier, exact Perron vector.
    N=1009;K=set(range(1,505));A={1,3,7,9};xs,E=graph(N,K,A)
    F,best,I=profile(K,xs,E,[1]*4,1,N,32)
    assert free(N,A) and F==Q(41,48) and best==1 and A<=I
    assert 2*F>=1+Q(32,504)
    print('localized clique: F(32), best retention, carrier cap',F,best,32)


def small():
    states=rows=positive=priced=strong=short=0;ex=None;wrap=0
    for n in range(4,10):
        N=2*n+1;K0=set(range(1,n+1))
        for a in range(3,n+1):
            for tup in combinations(sorted(K0),a):
                A=set(tup)
                if not free(N,A):continue
                carriers={frozenset(K0)}
                for r in range(2,N):
                    j=max(r*x%N for x in A)+1
                    carriers.add(frozenset(x for x in K0 if r*x%N<j))
                for K in carriers:
                    xs,E=graph(N,K,A)
                    if not E:continue
                    states+=1;w,R,U=bounds(a,E);U=min(U,a-1,len(K)-a)
                    for r in (1,next((r for r in range(3,N) if gcd(r,N)==1),1)):
                        I,d=minimum_span(N,K,A,r);short+=1
                        wrap+=any(not min(r*xs[i]%N,r*xs[j]%N)<=r*h%N<=max(r*xs[i]%N,r*xs[j]%N) for i,j,h in E)
                        for b in sorted({2,3,len(K)//2,len(K)-1}):
                            if not 1<=b<len(K):continue
                            F,best,J=profile(K,xs,E,w,r,N,b);p=Q(b,len(K));s=R/U*F
                            rows+=1;positive+=s>0
                            if s>p:
                                assert R/U*best>=s
                                strong+=2*s>=1+p
                                if Q(U,len(K))*(1-s)<=s-p:
                                    priced+=1
                                    if ex is None and len(A)>3 and len(A&J)>2 and r!=1:
                                        ex=(N,sorted(K),sorted(A),r,b,F,R,U,sorted(J),best)
    print('state rows, localization rows, positive, priced, strong, shortest-span checks, wrap rows',states,rows,positive,priced,strong,short,wrap)
    print('fresh-phase priced example',ex)


def triple_exit(N,K,x,z):
    d=(z-x)*pow(2,-1,N)%N;m=(x+z)*pow(2,-1,N)%N
    assert {x,m,z}<=K and 0 not in K and d
    g=gcd(d,N);n=N//g
    # First coset cut, with an ordinary phase band; omit if g=1.
    C={t for t in K if t%g==m%g}
    assert {x,m,z}<=C
    if g>1:
        assert C=={t for t in K if n*t%N==n*(m%g)}
    r0=pow(d//g,-1,n)
    r=next(r0+k*n for k in range(g) if g<=((r0+k*n)*m%N)<N-g)
    assert r*d%N==g
    y=r*m%N
    assert {x,m,z}=={t for t in C if y-g<=r*t%N<=y+g}
    return g,r


def exits():
    rows=nonunit=0
    for N in range(5,82,2):
        K=set(range(1,N))
        for m in K:
            for d in range(1,(N+1)//2):
                x,z=(m-d)%N,(m+d)%N
                if not x or not z:continue
                g,r=triple_exit(N,K,x,z);rows+=1;nonunit+=g>1
    print('exact triple exits, nonunit differences',rows,nonunit)


def parity_boxes():
    from random import Random
    P=31;N=2*P+1;K=set(range(1,P+1));a0={0,1,3,4,9,10,12,13}
    A={(11*x+9)%P or P for x in a0};assert free(N,A)
    a=len(A);alpha=Q(a,P);lam0=max(sum(x%2==j for x in A) for j in (0,1))-1
    assert lam0>=Q(a,2)-1
    rng=Random(142);rows=0;eps=Q(0);boxes=[]
    for _ in range(1000):
        I=set(K);cap=0
        for _ in range(rng.randint(1,3)):
            r=rng.randint(1,5);lo,hi=sorted((rng.randrange(N),rng.randrange(N)))
            I={x for x in I if lo<=r*x%N<=hi};cap+=r+1
        if not I:continue
        E=[sum(x%2==j for x in I) for j in (0,1)]
        B=[sum(x%2==j for x in I&A) for j in (0,1)]
        assert abs(E[0]-E[1])<=cap
        eps=max(eps,*(abs(b-alpha*e)/a for b,e in zip(B,E)))
        boxes.append((I,cap,E,B))
    for I,cap,E,B in boxes:
        m=len(I);eta=Q(cap,m)+2*eps*P/m
        U=Q(max(B)-1,m)
        assert U<=alpha*(1+eta)/2
        if U>0:assert Q(P,lam0)-1/U <= (2/alpha)*(Q(4,a)+eta)
        # All child edges have endpoints of the same original parity.
        xs,edges=graph(N,I,A&I)
        assert all(xs[i]%2==xs[j]%2 for i,j,h in edges)
        rows+=1
    print('parity box transfer rows, measured discrepancy',rows,eps)

if __name__=='__main__':
    examples();exits();parity_boxes();small()
