"""Exact finite checks of affine-rank folds and predeclared phase dictionaries."""
from fractions import Fraction as Q
from math import gcd
from random import Random
from verify_branch import free, sig, cert


def rank(rows):
    rows=[list(map(Q,r)) for r in rows]; k=0
    if not rows:return 0
    for j in range(len(rows[0])):
        i=next((i for i in range(k,len(rows)) if rows[i][j]),None)
        if i is None:continue
        rows[k],rows[i]=rows[i],rows[k]; v=rows[k][j]
        rows[k]=[x/v for x in rows[k]]
        for i in range(k+1,len(rows)):
            v=rows[i][j]
            if v:rows[i]=[a-v*b for a,b in zip(rows[i],rows[k])]
        k+=1
        if k==len(rows):break
    return k


def arank(N,K,axes):
    V=[tuple(r*x%N for r in axes) for x in sorted(K)]
    return rank([[a-b for a,b in zip(v,V[0])] for v in V[1:]])


def fold(N,K,A,axes,c,u,h=0):
    v={x:sum(t*(r*x%N) for t,r in zip(c,axes))-h*N for x in K}
    assert all(0<z<N for z in v.values()) and gcd(u,N)==1
    r=(-sum(t*s for t,s in zip(c,axes))*pow(u,-1,N))%N;assert r
    inv=pow(N,-1,u); cells={}
    for x,z in v.items():
        j=z*inv%u or u
        assert (j*N-z)%u==0 and r*x%N==(j*N-z)//u
        cells.setdefault(j,set()).add(x)
    cells=[cells[j] for j in sorted(cells)];ax=axes if r in axes else axes+(r,)
    d=arank(N,K,axes)
    assert arank(N,K,ax)<=d+1
    assert len({sig(N,ax,x) for x in K})<=2**(d+1)
    for I in cells:
        lo,hi=min(r*x%N for x in I),max(r*x%N for x in I)
        assert I=={x for x in K if lo<=r*x%N<=hi}
        assert arank(N,I,ax)<=d and len({sig(N,ax,x) for x in I})<=2**d
    a,m=len(A),len(K);q=lambda I:Q(len(A&I),a);p=lambda I:Q(len(I),m)
    T=sum(max(Q(0),q(I)-p(I)) for I in cells)
    if T:
        good=[I for I in cells if q(I)>=T/(2*u) and q(I)>p(I)]
        I=max(good,key=lambda I:q(I)/p(I))
        assert q(I)/p(I)>=1+T/2 and p(I)>=Q(a,m)*T/(2*u)
        lo,hi=min(r*x%N for x in I),max(r*x%N for x in I)
        E=[{x for x in K if r*x%N<=hi},{x for x in K if r*x%N>=lo}]
        J=max(E,key=lambda J:q(J)-p(J))
        assert J!=K and q(J)>p(J) and I<=J
    return r,cells,ax,T


def examples():
    N=1009;K0=set(range(1,505));K={x for x in K0 if 7*x%N<400};axes=(1,7)
    A={147,150,159,162,180,183,189,192,436,439,448,454,463,466,475,481}
    assert A<=K and free(N,A) and len(K)==228
    for u,expected_r,m in [(3,670,76),(2,1005,38)]:
        r,cells,ax,T=fold(N,K,A,axes,(1,1)+(0,)*(len(axes)-2),u)
        I=max(cells,key=lambda I:Q(len(A&I),len(I)))
        assert r==expected_r and len(I)==m and A<=I
        assert arank(N,I,ax)==2 and len({y-x for x,y in zip(sorted(I),sorted(I)[1:])})>1
        print('rank-two fold',u,r,'size',len(K),'->',m,'T',T,'phase band',min(r*x%N for x in I),max(r*x%N for x in I))
        K,axes=I,ax
    assert cert(N,K,A,axes,8)
    N=15;K={1,2,3,5,6,7};A={1,2,5,6}
    assert free(N,A) and arank(N,K,(1,3))==2
    r,cells,ax,T=fold(N,K,A,(1,3),(1,1),2)
    assert r==13 and T==0 and sorted(map(len,cells))==[3,3]
    print('neutral nonprogression fold',r,T)
    # Without the no-wrap condition, a residue fiber can split into separated phase bands.
    N=7;K={1,2,3};r=2;u=2;v={x:3*x for x in K}
    assert r==(-3*pow(u,-1,N))%N
    I={x for x in K if v[x]%u==1};assert I=={1,3}
    lo,hi=min(r*x%N for x in I),max(r*x%N for x in I)
    assert {x for x in K if lo<=r*x%N<=hi}!=I
    print('wrap obstruction',N,sorted(I),lo,hi)
    # Spectral trigger certified by rational phase-bin error and pi<22/7.
    N=10007;K={x for x in range(1,5004) if 7*x%N<4000};u=31
    A={124,310,372,465,1464,1681,2928,3145,3207,3300,3331,4299,4454,4547,4578,4764}
    assert A<=K and free(N,A) and len(K)==2285
    r,cells,ax,T=fold(N,K,A,(1,7),(1,1),u)
    I=next(I for I in cells if A<=I)
    v=[x+7*x%N for x in K];osc=max(v)-min(v)
    l1=sum(abs(Q(len(J),len(K))-Q(1,u)) for J in cells)
    E=Q(44,7)*osc/(u*N)
    assert (r,len(I),osc,l1,E)==(2905,75,8851,Q(1094,70835),Q(389444,2171519))
    assert len(cells)==u and 1-l1-E>Q(4,5) and E<Q(2,5)
    assert arank(N,I,ax)==2 and cert(N,I,A,ax,8)
    print('spectral trigger: delta>4/5, error<2/5, q,p',1,Q(len(I),len(K)))


def random_folds():
    rng=Random(142);rows=positive=0
    for _ in range(2500):
        N=rng.randrange(15,101,2);r=rng.randrange(2,N);j=rng.randrange(2,N)
        K={x for x in range(1,(N+1)//2) if r*x%N<j}
        if len(K)<3:continue
        A=set()
        for x in sorted(K,key=lambda _:rng.random()):
            if rng.randrange(2) and free(N,A|{x}):A.add(x)
        if not A:continue
        c=(rng.randint(-3,3),rng.randint(-3,3));u=rng.randrange(2,9)
        if gcd(N,u)>1:continue
        z=[c[0]*x+c[1]*(r*x%N) for x in K];h=min(z)//N
        if not all(h*N<t<(h+1)*N for t in z):continue
        _,_,_,T=fold(N,K,A,(1,r),c,u,h);rows+=1;positive+=bool(T)
    print('random convex rank-fold rows, positive TV',rows,positive)


def prefix_net(P,N,r,h):
    U=set(range(1,P+1));prefixes=[frozenset(x for x in U if r*x%N<j) for j in range(N+1)]
    buckets={}
    for I in prefixes:buckets.setdefault(len(I)//h,set()).add(I)
    net=set()
    for F in buckets.values():
        net.add(min(F,key=len));net.add(max(F,key=len))
    for I in prefixes:
        lo=max((J for J in net if J<=I),key=len);hi=min((J for J in net if I<=J),key=len)
        assert len(hi-lo)<h
    return prefixes,net


def dictionary_checks():
    P=31;N=2*P+1;U=frozenset(range(1,P+1));axes=(1,7,21);h=3
    bands=[];nets=[];count=0
    for r in axes:
        F,G=prefix_net(P,N,r,h)
        F=sorted(set(F),key=len);G=sorted(G,key=len)
        S={J-I for I in F for J in F if I<=J};T={J-I for I in G for J in G}
        for I in S:
            # construct brackets from the two endpoints rather than search all sets
            l,z=next((l,z) for l in F for z in F if l<=z and z-l==I)
            l0=max((J for J in G if J<=l),key=len);l1=min((J for J in G if l<=J),key=len)
            z0=max((J for J in G if J<=z),key=len);z1=min((J for J in G if z<=J),key=len)
            low=z0-l1;high=z1-l0
            assert low<=I<=high and low in T and high in T and len(high-low)<=2*(h-1)
            count+=1
        bands.append(list(S));nets.append(list(T))
    A0={0,1,3,4,9,10,12,13};a=len(A0);alpha=Q(a,P)
    A={(11*x+9)%P or P for x in A0};assert free(N,A)
    rng=Random(142);tests=0
    for _ in range(5000):
        K=U&set(rng.choice(bands[0]))&set(rng.choice(bands[1]));I=K&set(rng.choice(bands[2]))
        if not K or not A&K:continue
        errK=abs(len(A&K)-alpha*len(K));errI=abs(len(A&I)-alpha*len(I))
        assert abs(Q(len(A&I),len(A&K))-Q(len(I),len(K)))<= (errK+errI)/len(A&K)
        tests+=1
    # Exact two-point affine-group first/second moments for actual nonprogression boxes.
    for _ in range(20):
        S=set(rng.choice(bands[0]))&set(rng.choice(bands[1]))&set(rng.choice(bands[2]))
        vals=[len(S&{(r*x+t)%P or P for x in A0}) for r in range(1,P) for t in range(P)]
        z=Q(len(S),P);mu=a*z
        assert Q(sum(vals),len(vals))==mu
        assert Q(sum(v*v for v in vals),len(vals))-mu*mu==a*z*(1-z)*Q(P-a,P-1)
    print('phase band brackets, descendant error checks, moment boxes',count,tests,20)


if __name__=='__main__':
    examples();random_folds();dictionary_checks()
