"""H=2. Exact integer sweeps, independently matched ranks, rational Fourier enclosures."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import factorial

def profile(N,K,A,axes,r):
    m,a=len(K),len(A)
    y={x:r*x%N for x in K}
    labels={x:tuple(j*x%N%2 for j in axes+(r,)) for x in A}
    V=0
    E=dict.fromkeys(labels.values(),0)
    for i in range(1,N+1):
        for prefix in (True,False):
            I={x for x in K if (y[x]<i)==prefix}
            B=I&A
            V+=max(0,m*len(B)-a*len(I))
            if len(set(labels[x] for x in B))>2:
                for c in E:
                    E[c]+=max(0,2*m*sum(labels[x]!=c for x in B)-a*len(I))
    # Unit masses 1/(am), reflected order for suffixes.
    for c in E:
        cost=0
        for s in (1,-1):
            z={x:(y[x] if s==1 else N-1-y[x]) for x in K}
            starts=sorted(min(z[x] for x in A if labels[x]==k) for k in E)
            if len(starts)<3:continue
            h=starts[2]
            supply=sorted([z[x] for x in K]*a)
            demand=sorted([z[x] for x in A if labels[x]!=c]*(2*m))
            supply.extend([N if s==1 else N-1]*max(0,len(demand)-len(supply)))
            cost+=sum(max(0,p-max(d,h)) for d,p in zip(demand,supply))
        assert cost==E[c]
    return V,min(E.values())

@lru_cache(None)
def cosine(k,N):
    # 3.1415926 < pi < 3.1415927. Angle error < 1e-7.
    x=Q(31415926,10**7)*2*min(k,N-k)/N
    y=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(12))
    assert Q(22,7)**24/factorial(24)<Q(1,10**8)
    return int(y*10**7) # absolute error below 3 units

def check(N,K,A,axes,B,D,r,t,prefix,lo,hi):
    m,a,b,d=map(len,(K,A,B,D))
    assert A<=K and B|D<=A and not B&D and a>2 and 2*(b+d)>=a
    assert len({tuple(j*x%N%2 for j in axes) for x in B|D})==1
    assert all((x+z)*pow(2,-1,N)%N not in A for x,z in combinations(A,2))
    rows={j:profile(N,K,A,axes,j) for j in range(1,N)}
    assert all((e*24*31415926>a*a*N*10**7)==(e*24*31415927>a*a*N*10**7)
               for v,e in rows.values())
    F=[j for j,(v,e) in rows.items() if e*24*31415926>a*a*N*10**7]
    def avg(j,x,S):
        return Q(sum(cosine((j*(x-y))%N,N) for y in S),10**7*len(S))
    mids=[(x+z)*pow(2,-1,N)%N for x in B for z in D]
    raw=sum(avg(j,x,K)-avg(j,x,A) for j in F for x in mids)/N
    err=Q(6*len(F)*b*d,10**7*N)
    # raw/sqrt(bd) in (lo,hi)/10000
    assert raw>err and (raw-err)**2>Q(lo,10000)**2*b*d
    assert (raw+err)**2<Q(hi,10000)**2*b*d
    if r is None:
        assert (Q(lo,10000)+Q(a,6*m))**2>Q(b*d,m*m)
        return
    assert (Q(hi,10000)+Q(a,6*m))**2<Q(b*d,m*m)
    assert r not in F
    diff=lambda x:avg(r,x,K)-avg(r,x,A)
    delta2=sum(map(diff,K))/m-sum(map(diff,A))/a
    assert delta2-Q(12,10**7)>Q(a,6*m)**2
    I={x for x in K if (r*x%N<t)==prefix}
    C=I&A
    assert 2*N*(m*len(C)-a*len(I))>=rows[r][0]
    sig=[tuple(j*x%N%2 for j in axes+(r,)) for x in C]
    assert 2*max(map(sig.count,sig))>=len(C)
    print('F',F,'r,V,E',r,*rows[r],'child',sorted(I),sorted(C))
    return I,C

I,C=check(21,set(range(1,11)),{1,2,4,8,10},(1,),{2,4},{8,10},5,6,False,957,959)
check(21,I,C,(1,5),{2},{4,10},1,3,True,1046,1048)
I,C=check(17,set(range(1,9)),{1,5,7,8},(1,),{1},{5,7},1,4,False,635,637)
check(17,I,C,(1,),{5},{7},None,None,None,1321,1324)
K=set(range(1,9))
A={1,3,6,7}
assert profile(17,K,A,(1,),8)==(64,24)
I={x for x in K if 8*x%17<15}
assert A<=I and len(I)==6
rows=[profile(17,I,A,(1,8),r) for r in range(1,17)]
assert all(2*e>v for v,e in rows)
print('blocked',rows)
cnt=0
for N in (9,11,13,15):
    K=set(range(1,(N+1)//2))
    for a in range(3,6):
        for A in combinations(K,a):
            for r in range(1,N):
                profile(N,K,set(A),(1,),r)
                cnt+=1
print('extra transport comparisons',cnt)
