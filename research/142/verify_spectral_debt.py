"""Exact rational certificates for spectral midpoint reserve, #142 k=3."""
from fractions import Fraction as Q
from itertools import combinations, product, permutations
from math import prod


def free(N,A):
    inv=pow(2,-1,N)
    return all((x+z)*inv%N not in A for x,z in combinations(A,2))


def graph(N,K,A):
    inv=pow(2,-1,N);xs=sorted(A); ix={x:i for i,x in enumerate(xs)}
    return xs,[(ix[x],ix[z],(x+z)*inv%N) for x in xs for z in xs
               if x!=z and (x+z)*inv%N in K]


def times(a,E,w):
    v=[0]*a
    for i,j,_ in E:v[i]+=w[j]
    return v


def bounds(a,E,iterations=12):
    w=[1]*a
    for _ in range(iterations):w=[x+y for x,y in zip(w,times(a,E,w))]
    v=times(a,E,w);norm=sum(x*x for x in w);Z=sum(x*y for x,y in zip(w,v))
    R=Q(Z,norm);U=max(Q(y,x) for x,y in zip(w,v))
    assert R<=U<=a-1
    return w,R,U


def exact_components(a,E):
    nbr=[set() for _ in range(a)]
    for i,j,_ in E:nbr[i].add(j)
    left=set(range(a));sizes=[]
    while left:
        C={min(left)};todo=list(C)
        while todo:
            v=todo.pop()
            for u in nbr[v]-C:C.add(u);todo.append(u)
        left-=C
        assert all(nbr[i]==C-{i} for i in C)
        sizes.append(len(C))
    return sorted(sizes)


def check_cut(N,K,A,xs,E,w,R,U,I):
    a,m=len(A),len(K);B=A&I;p=Q(len(I),m)
    inside={i for i,x in enumerate(xs) if x in I}; Z=sum(w[i]*w[j] for i,j,_ in E)
    if not inside or not Z:return None
    norm=sum(x*x for x in w);tn=sum(w[i]**2 for i in inside);t=Q(tn,norm)
    mu=Q(sum(w[i]*w[j] for i,j,_ in E if i in inside),Z)
    b=Q(sum(w[i]*w[j] for i,j,_ in E if i in inside and j not in inside),Z)
    l=Q(sum(w[i]*w[j] for i,j,h in E if i in inside and j in inside and h not in I),Z)
    z=sum(w[i]*w[j] for i,j,h in E if i in inside and j in inside and h in I)
    e=Q(z,Z);assert e==mu-b-l
    v=times(a,E,w)
    err=sum(abs(Q(w[i]*v[i],Z)-Q(w[i]**2,norm)) for i in range(a))/2
    assert abs(mu-t)<=err and e>=t-err-b-l
    s=Q(z,tn)/U;assert s==R/U*e/t and 0<=s<=1
    ys,E2=graph(N,I,B); assert len(E2)==sum(i in inside and j in inside and h in I for i,j,h in E)
    if z:
        ww,R2,U2=bounds(len(B),E2,6)
        assert Q(z,tn)<=U2 and R2<=U2
        assert Q(z,tn)<=len(B)-1
        # Certified lower bound on reciprocal reserve drop uses U/M.
        if s>p:
            drop=(s-p)/(Q(U,m)*s)
            assert drop>0
            # independent exact bound from the child's Rayleigh certificate
            assert drop==Q(m,U)-Q(len(I)*tn,z)
        strong=s>p and 2*s>=1+p
        priced=s>p and Q(U,m)*(1-s)<=s-p
        balanced=s>=Q(1,3) and s-p>=Q(U,26*m)
        if strong:assert priced and (1-s)/s<=drop
        if priced:assert (1-s)/s<=drop
        if balanced:assert drop>=Q(1,26)
        return bool(strong),bool(priced),bool(balanced),s
    return False,False,False,s


def examples():
    N=45;K=set(range(1,23));A={2,3,5,6,11,12,15};I={x for x in K if x>=3}
    assert free(N,A);xs,E=graph(N,K,A);ys,E2=graph(N,I,A&I)
    assert exact_components(len(A),E)==[3,4] and exact_components(len(A&I),E2)==[2,4]
    assert Q(len(E),len(A)*len(K))==Q(9,77) and Q(len(E2),len(A&I)*len(I))==Q(7,60)<Q(9,77)
    assert Q(len(A&I),len(I))<Q(len(A),len(K))
    w=[int(x%2==1) for x in xs];R=U=Q(3)
    s=check_cut(N,K,A,xs,E,w,R,U,I);assert s[:3]==(True,True,True) and s[3]==1
    print('density and uniform reserve both fall, spectral reserve 3/22 -> 3/20, spectral retention 1')
    # Old blocked state: spectral and uniform reserve rise on a density-losing step.
    N=13;K={1,2,3,5,6};A={1,2,5,6};I={1,2,3,5}
    assert free(N,A);xs,E=graph(N,K,A);ys,E2=graph(N,I,A&I)
    assert exact_components(len(A),E)==[1,1,2] and exact_components(len(A&I),E2)==[1,2]
    w=[int(x in (1,5)) for x in xs];assert check_cut(N,K,A,xs,E,w,Q(1),Q(1),I)[0]
    print('old blocked state: spectral reserve 1/5 -> 1/4')
    # Strict spectral compression is not universal: all ordinary cuts, exact
    # radius via parity-clique structure on a one-dimensional old carrier.
    N=19;K=set(range(1,10));A={1,3,7,9};assert free(N,A)
    xs,E=graph(N,K,A);assert exact_components(4,E)==[4]
    rows=0;best=Q(0);term=False
    for r in range(1,N):
        for j in range(1,N+1):
            P={x for x in K if r*x%N<j}
            for I in (P,K-P):
                B=A&I
                if not B or I==K:continue
                _,E2=graph(N,I,B)
                # Exact PSD certificate for (|I|/3)Id-G_child:
                # every principal minor is nonnegative (at most four vertices).
                a2=len(B);adj={(i,k) for i,k,_ in E2};U=Q(len(I),3)
                for z in range(1,a2+1):
                    for J in combinations(range(a2),z):
                        det=Q(0)
                        for perm in permutations(range(z)):
                            inv=sum(perm[i]>perm[j] for i in range(z) for j in range(i+1,z))
                            det+=(-1)**inv*prod(U if i==perm[i] else -int((J[i],J[perm[i]]) in adj) for i in range(z))
                        assert det>=0,(r,j,I,B,J,det)
                if len(B)==2 and len(E2)==2:term=True
                rows+=1;best=max(best,Q(U,len(I)))
    assert term and best==Q(1,3)
    print('no strict spectral gain on all proper ordinary cuts:',rows,'rows; terminal exists')


def crt_example():
    # s restricted coordinates separate cliques; d unrestricted midpoint
    # coordinates supply all edges of each clique. No ambient enumeration.
    ps=(7,11,13,17,19,23);s=3;d=3;N=prod(ps)
    coeff=[(N//p)*pow(N//p,-1,p) for p in ps]
    def crt(v):return sum(x*c for x,c in zip(v,coeff))%N
    K={crt(v) for v in product(*[range(1,3) if i<s else range(1,(p+3)//2+1) for i,p in enumerate(ps)])}
    A={crt(v) for v in product((1,2),repeat=s+d)}
    I={x for x in K if sum(x%p for p in ps[:s])==s}
    assert A<=K and free(N,A) and len(A)==64 and len(K)==11440
    assert len(I)==1430 and len(A&I)==8
    xs,E=graph(N,K,A);ys,E2=graph(N,I,A&I)
    assert exact_components(len(A),E)==[8]*8 and exact_components(len(A&I),E2)==[8]
    w=[int(x in I) for x in xs];ans=check_cut(N,K,A,xs,E,w,Q(7),Q(7),I)
    assert ans[0] and ans[3]==1
    print('CRT mixed cut: K',len(K),'->',len(I),'A',len(A),'->',len(A&I),'radius 7 -> 7')


def small():
    states=rows=positive=strong=priced=balanced=0
    for n in range(3,9):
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
                    states+=1;w,R,U=bounds(a,E)
                    # Deduplicate actual child sets across phases and thresholds.
                    cuts=set()
                    for r in range(1,N):
                        for j in {r*x%N+1 for x in K}:
                            P=frozenset(x for x in K if r*x%N<j)
                            for I in (P,K-P):
                                if I and I!=K and A&I:cuts.add(I)
                    for I in cuts:
                        ans=check_cut(N,K,A,xs,E,w,R,U,I);assert ans is not None
                        st,pr,ba,s=ans;rows+=1;positive+=s>0;strong+=st;priced+=pr;balanced+=ba
    print('state rows, actual child rows, positive spectral certificates, strong, self-financing, balanced',states,rows,positive,strong,priced,balanced)


if __name__=='__main__':examples();crt_example();small()
