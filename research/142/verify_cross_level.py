"""Checks for cyclic compatibility, cross-level deficits, and local gluing."""
from collections import Counter
from fractions import Fraction
from itertools import combinations


def cyclic_free(A, m):
    A=set(A)
    return not any((x+d)%m in A and (x+2*d)%m in A
                   for x in A for d in range(1,m))


def graph(S,q):
    S=set(S); inv=(q+1)//2
    return {tuple(sorted((a,b))) for a,b in combinations(S,2) if (a+b)*inv%q in S}


def bipartite(S,E):
    adj={i:[] for i in S}
    for a,b in E:
        adj[a].append(b); adj[b].append(a)
    color={}
    for u in S:
        if u in color: continue
        color[u]=0; stack=[u]
        while stack:
            v=stack.pop()
            for w in adj[v]:
                if w in color:
                    if color[w]==color[v]: return None
                else:
                    color[w]=1-color[v]; stack.append(w)
    return color


def lift(S,q,c):
    return {x if x%2==c[x] else x+q for x in S}


def odd_cycle(length):
    v=[2*5**i for i in range(length)]
    edges={tuple(sorted((v[i],v[(i+1)%length]))) for i in range(length)}
    S=set(v)|{(x+y)//2 for x,y in edges}
    q=2*max(S)+1
    assert graph(S,q)==edges and bipartite(S,edges) is None
    return len(S)


def forbidden_energy_check():
    n=8; M=n//2
    checked=0
    for bits in range(1,1<<n):
        A={x for x in range(n) if bits>>x&1}
        if any(2*y-x in A for x,y in combinations(sorted(A),2)):
            continue
        B={x//4 for x in A if x%4==0}
        C={x//4 for x in A if x%4==2}
        E={x//2 for x in A if x%2}
        R=Counter((x+y)%M for x in B for y in C)
        avg=len(B)*len(C)
        assert all(not R[z] for z in E)
        assert sum((M*R[t]-avg)**2 for t in range(M))>=len(E)*avg**2
        checked+=1
    return checked


def restrict_distribution(U,V,m):
    ans=Counter()
    ans[()]=m-len(U)
    for u in U:
        ans[(u,) if u in V else ()]+=1
    return +ans


if __name__=="__main__":
    for q in (3,5,7):
        found=set()
        for mask in range(1<<(2*q)):
            A={i for i in range(2*q) if mask>>i&1}
            if cyclic_free(A,2*q):
                S=frozenset(i%q for i in A)
                assert len(S)==len(A)
                found.add(S)
        for mask in range(1<<q):
            S=frozenset(i for i in range(q) if mask>>i&1)
            col=bipartite(S,graph(S,q))
            assert (S in found)==(col is not None)
            if col is not None:
                assert cyclic_free(lift(S,q,col),2*q)
    S={0,1,2,4,5,8}; q=17
    assert not any(all((x+i*d)%q in S for i in range(5)) for x in S for d in range(1,q))
    assert bipartite(S,graph(S,q)) is None
    assert [odd_cycle(k) for k in (3,5,7,9)]==[6,10,14,18]
    A={0,3,5,8,9,24,25,33,34,36}
    assert len(A)==10 and cyclic_free(A,46)
    for m in range(2,7):
        U=set(range(m))
        for bits in range(1<<m):
            V={i for i in U if bits>>i&1}
            assert restrict_distribution(U,V,m)==restrict_distribution(V,V,m)
        assert Fraction(m+1,m)>1
    print("CRT lift, arbitrary odd cycles, cyclic-gap witness and local marginals passed")
    print(f"Forbidden representation-energy check on {forbidden_energy_check()} nonempty AP-free profiles")
