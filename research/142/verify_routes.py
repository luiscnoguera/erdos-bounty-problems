"""Independent finite checks for the additional Erdős #142 routes."""
from itertools import product

PERIODS = {
    10: "01100000011", 11: "011000000000011011000011",
    12: "011000110000001010011001000001000010110001101000010000010011001010000001100011010000010001101000100000001010011000010110001100000000110001101000011001010000000100010110001000001",
    13: "1100011010000000010", 14: "0001011000110100000",
    15: "1010000000010110001",
}


def certify(D, word, steps=None):
    steps = tuple(range(1, D+1) if steps is None else steps)
    p, q = word.count("1"), len(word)
    assert all(any(word[(i+j*d)%q] == "0" for j in range(3))
               for i in range(q) for d in steps)
    mask = (1<<D)-1
    active = sum(1<<(d-1) for d in steps)
    states, seen, edges = [0], {0}, []
    for u in states:
        H, F = u & mask, u >> D
        for b in range(1 if F&1 else 2):
            v = (((H<<1)|b)&mask) | (((F>>1)|((H&active) if b else 0))<<D)
            edges.append((u,v,b))
            if v not in seen:
                seen.add(v)
                states.append(v)
    h = dict.fromkeys(states, 0)
    for _ in states:
        changed = False
        for u,v,b in edges:
            z = h[u]+q*b-p
            if h[v] < z:
                h[v] = z
                changed = True
        if not changed:
            break
    assert all(q*b-p <= h[v]-h[u] for u,v,b in edges)
    return p,q,len(states)


def raw_state_count(D):
    seen, states = {0}, [0]
    mask = (1 << (2*D))-1
    for u in states:
        ok = all(not (u >> (d-1) & u >> (2*d-1) & 1) for d in range(1,D+1))
        for b in range(1+ok):
            v = ((u<<1)|b)&mask
            if v not in seen:
                states.append(v)
                seen.add(v)
    return len(states)


def direct_free(A):
    A = set(A)
    return all(2*y-x not in A for x in A for y in A if x<y)


def transitions(M, digits):
    acc = [0]*6
    for c in (-1,0,1):
        for seen in (0,1):
            for x,y,z in product(digits, repeat=3):
                a,r = divmod(x+z-2*y+c, M)
                if r==0 and -1<=a<=1:
                    acc[2*(c+1)+seen] |= 1 << (2*(a+1)+(seen or (x!=y or y!=z)))
    return acc


def move(states, relation):
    dst=0
    for i in range(6):
        if states>>i&1:
            dst |= relation[i]
    return dst


def product_max(M,horizon):
    opts=[]
    for mask in range(1,1<<M):
        ds=tuple(i for i in range(M) if mask>>i&1)
        opts.append((ds,transitions(M,ds)))
    dp={4:(1,())}
    for _ in range(horizon):
        nd={}
        for st,(value,seq) in dp.items():
            for ds,rel in opts:
                s=move(st,rel)
                if s&8: continue
                v=value*len(ds)
                if s not in nd or nd[s][0]<v: nd[s]=(v,seq+(ds,))
        dp=nd
    repeat=0
    for ds,rel in opts:
        s=4
        for _ in range(horizon): s=move(s,rel)
        if not s&8: repeat=max(repeat,len(ds)**horizon)
    return max(dp.values()), repeat


def pack(M, alphabets):
    return [sum(d*M**i for i,d in enumerate(combo)) for combo in product(*alphabets)]


if __name__ == "__main__":
    assert raw_state_count(9)==9526 and certify(9,"1101100000")[2]==2057
    assert raw_state_count(13)==204380
    want={10:(4,11),11:(8,24),12:(56,177),13:(6,19),14:(6,19),15:(6,19)}
    for D,w in PERIODS.items():
        p,q,n=certify(D,w)
        assert (p,q)==want[D]
        print(f"D={D}: density {p}/{q}, {n} compressed states")
    # Upper certificate uses only these seven steps; period passes all nine.
    assert certify(9, "1101100000",(1,2,3,5,7,8,9))[:2]==(4,10)
    assert direct_free(pack(5,((0,3,4),(0,3,5))))
    assert not direct_free(pack(5,((0,1,4),(0,3,5))))
    (best, ds), repeat=product_max(6,4)
    A=pack(6,ds)
    assert best==len(set(A))==72 and direct_free(A)
    print(f"Four radix-6 positions: product maximum {best}; same alphabet repeated {repeat}")
