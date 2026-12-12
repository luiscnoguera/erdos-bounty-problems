"""Independent finite checks for the cross-repository decomposition."""
from fractions import Fraction as Q
from math import gcd
from itertools import combinations


def progression(A, k):
    if not A:
        return False
    return any(all(x+i*d in A for i in range(k))
               for x in A for d in range(1, (max(A)-x)//(k-1)+1))


def residue_test(A, n, k, q):
    T=[{x//q for x in A if x%q==r} for r in range(q)]
    for a in range(q):
        for b in range(q):
            for X in range(n//q+1):
                for J in range(n//q+1):
                    if b+q*J==0 or a+q*X+(k-1)*(b+q*J)>=n:
                        continue
                    if all(X+i*J+(a+i*b)//q in T[(a+i*b)%q] for i in range(k)):
                        return True
    return False


def admissible_masks(word, k, D):
    # F[j]: a completed prefix forbids the jth upcoming site.
    F = 0
    for n,b in enumerate(word):
        if b and F & 1:
            return False
        F >>= 1
        if b:
            for d in range(1,D+1):
                if n >= (k-2)*d and all(word[n-i*d] for i in range(1,k-1)):
                    F |= 1 << (d-1)
    return True


def carrying_vectors(k):
    edges = sorted({Q(a,b) for b in range(1,k) for a in range(b+1)})
    betas = edges[:-1]+[(a+b)/2 for a,b in zip(edges,edges[1:])]
    carries=set()
    for beta in betas:
        cuts=sorted({Q(0),Q(1)}|{(-i*beta)%1 for i in range(k)})
        for alpha in cuts[:-1]+[(a+b)/2 for a,b in zip(cuts,cuts[1:])]:
            floors=[(alpha+i*beta)//1 for i in range(k)]
            carries.add(tuple(2*floors[i]-floors[i-1]-floors[i+1] for i in range(1,k-1)))
    return carries


def shifted_profiles(A, check_even, check_odd):
    E={x//2 for x in A if x%2==0}
    O={x//2 for x in A if x%2==1}
    ban_o={(u+v-1)//2 for u,v in combinations(E,2) if (u+v)%2}
    ban_e={(u+v+1)//2 for u,v in combinations(O,2) if (u+v)%2}
    return (not progression(E,3) and not progression(O,3)
            and (not check_even or not (O&ban_o))
            and (not check_odd or not (E&ban_e)))


def carry4_matrix_base6():
    from itertools import product
    M=6
    alphabets=[]
    for mask in range(1,1<<M):
        S={i for i in range(M) if mask>>i&1}
        if progression(S,4):
            continue
        defects={(x+z-2*y,y+w-2*z) for x,y,z,w in product(S,repeat=4)}
        alphabets.append((len(S),defects))
    vectors=[(0,0),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0)]
    states=[0]
    seen={0}
    W={}
    for st in states:
        carries=[c for i,c in enumerate(vectors) if st>>i&1 or i==0]
        for w,E in alphabets:
            if any(c!=(0,0) and (-c[0],-c[1]) in E for c in carries):
                continue
            nxt=set()
            for c in carries:
                for a,b in E:
                    u,r=divmod(a+c[0],M)
                    v,s=divmod(b+c[1],M)
                    if r==s==0 and (u,v)!=(0,0):
                        nxt.add((u,v))
            if not nxt<=set(vectors):
                raise AssertionError("unanticipated carry vector")
            t=sum(1<<i for i,c in enumerate(vectors) if c in nxt)
            if t not in seen:
                states.append(t)
                seen.add(t)
            W[st,t]=max(W.get((st,t),0),w)
    h={0:10,36:16,46:16,116:16,126:25}
    assert len(alphabets)==55 and len(W)==19 and seen==set(h)
    assert all(w*w*h[s]<=10*h[t] for (s,t),w in W.items())
    assert W[0,126]==5 and W[126,0]==2
    A={a+6*b for a in (0,1,2,4,5) for b in (0,2)}
    assert len(A)==10 and not any(all((x+i*d)%36 in A for i in range(4))
                                  for x in A for d in range(1,36))
    print("k=4, radix 6: 5 reachable states and exact squared growth 10")


if __name__ == "__main__":
    for m in range(1<<8):
        A={i for i in range(8) if m>>i&1}
        for k in (3,4,5):
            for q in (2,3,4):
                assert residue_test(A,8,k,q)==progression(A,k)
            assert admissible_masks([m>>i&1 for i in range(8)],k,7)==(not progression(A,k))
        assert shifted_profiles(A,True,True)==(not progression(A,3))
    for x,y in ((True,True),(True,False),(False,True)):
        best=max(m.bit_count() for m in range(1<<8)
                 if shifted_profiles({i for i in range(8) if m>>i&1},x,y))
        assert best==(4 if x and y else 5)
    for k in (3,4,5,6,8,10,12,15,20,30):
        C=carrying_vectors(k)
        formula=sum((k-q)*sum(gcd(a,q)==1 for a in range(1,q+1)) for q in range(1,k))
        assert len(C)==formula
        for c in C:
            nz=[a for a in c if a]
            assert all(u==-v for u,v in zip(nz,nz[1:]))
        print(f"k={k}: {len(C)} ambient carry vectors")
    carry4_matrix_base6()
    print("Residue, interface and future-mask checks passed")
