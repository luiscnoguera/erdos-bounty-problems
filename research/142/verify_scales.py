"""Executable checks for the multiscale and finite-automaton tools."""
from itertools import product
from verify_routes import certify, direct_free

PERIODS = {16:"1000110100000000101", 17:"0001101000000001011", 18:"0001101000000001011", 19:"000000110010100110010100000"}


def future_quotient(D):
    """Reachable compressed graph and exact bounded-language minimization."""
    mask = (1<<D)-1
    states, ix, out = [0], {0:0}, []
    for u in states:
        H, F = u&mask, u>>D
        def put(b):
            v=(((H<<1)|b)&mask) | (((F>>1)|(H if b else 0))<<D)
            if v not in ix:
                ix[v]=len(states)
                states.append(v)
            return ix[v]
        out.append((put(0), -1 if F&1 else put(1)))
    C = [0]*len(states)
    for _ in range(2*D):
        ids={}
        C=[ids.setdefault((C[a], -1 if b<0 else C[b]),len(ids)) for a,b in out]
    return len(states),len(ids)


def digit_matrix(M):
    W=[[0]*3 for _ in range(3)]
    for bits in range(1,1<<M):
        D=[i for i in range(M) if bits>>i&1]
        if not direct_free(D): continue
        E={x+z-2*y for x,y,z in product(D,repeat=3)}
        for i,C in enumerate([set(),{1},{-1,1}]):
            if any(-c in E for c in C): continue
            dest={a for a in (-1,1) if any(M*a-c in E for c in C|{0})}
            W[i][len(dest)]=max(W[i][len(dest)], len(D))
    return W


def check_ternary(mask, D):
    def digit_ok(x):
        return all(x//3**j%3!=2 for j in mask)
    for s in range(1,D+1):
        j=0; d=s
        while d%3==0:
            d//=3; j+=1
        if j in mask:
            for x in range(3**(max(mask)+1)):
                assert not (digit_ok(x) and digit_ok(x+s) and digit_ok(x+2*s))


if __name__ == "__main__":
    check_ternary((0,2), 45)
    assert all(2**n%3!=0 for n in range(60))
    for M,W0,L,h in [(6,[[2,3,4],[2,2,3],[2,0,2]],8,[8,9,16]),
                      (14,[[4,5,8],[3,4,5],[3,3,4]],24,[3,4,8])]:
        W=digit_matrix(M)
        assert W==W0
        assert all(w*w*h[i]<=L*h[j] for i,row in enumerate(W) for j,w in enumerate(row))
        assert W[0][2]*W[2][0]==L
        print(f"radix {M}: certified optimal squared per-position growth {L}")
    for D,word in PERIODS.items():
        report=certify(D,word)
        if D==19:
            assert report==(8,27,792484)
            print("D=19: density 8/27, 792484 compressed states")
            continue
        assert report[:2]==(6,19)
        n,k=future_quotient(D)
        if D==18:
            assert k==391731
        else:
            assert (n,k)=={16:(123770,114252),17:(237598,220832)}[D]
        print(f"D={D}: density 6/19, {n} compressed states, {k} continuation classes")
