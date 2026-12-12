"""Exact checks for the Erdős #142 case study. Python 3.10+, no dependencies."""
from collections import Counter


def progressions(xs):
    A = set(xs)
    return {(x, y, 2*y-x) for x in A for y in A if x < y and 2*y-x in A}


def differences(A):
    return Counter(y-x for x in A for y in A if x < y)


def exhaustive_incidence(n):
    triple_masks = [(1 << x) | (1 << (x+d)) | (1 << (x+2*d))
                    for d in range(1, (n+1)//2) for x in range(n-2*d)]
    best = 0
    for s in range(1 << n):
        direct = sum(s & m == m for m in triple_masks)
        via_edges = 0
        for d in range(1, (n+1)//2):
            e = s & (s >> d)
            via_edges += 2*e.bit_count() - (e | (e << d)).bit_count()
        assert direct == via_edges
        if direct == 0:
            best = max(best, s.bit_count())
    return best


def extremal(n):
    best, witness = 0, 0
    pairs = [[(1 << (x-d), 1 << (x+d)) for d in range(1, min(x,n-1-x)+1)]
             for x in range(n)]

    def dfs(x, chosen, banned, count):
        nonlocal best, witness
        while x < n and banned & (1 << x):
            x += 1
        if count+n-x <= best:
            return
        if x == n:
            best, witness = count, chosen
            return
        more = banned
        for lo, hi in pairs[x]:
            if lo & chosen:
                more |= hi
        dfs(x+1, chosen | (1 << x), more, count+1)
        dfs(x+1, chosen, banned, count)

    dfs(0, 0, 0, 0)
    assert witness.bit_count() == best
    assert not progressions(i for i in range(n) if witness & (1 << i))
    return best


def density_certificate(D, word):
    bits = list(map(int, word))
    p, q = sum(bits), len(bits)
    assert all(not (bits[i] and bits[(i+d)%q] and bits[(i+2*d)%q])
               for i in range(q) for d in range(1, D+1))
    states = [0]
    seen = {0}
    edges = []
    mask = (1 << (2*D))-1
    for u in states:
        allow_one = not any((u >> (d-1)) & (u >> (2*d-1)) & 1
                            for d in range(1, D+1))
        for b in range(2 if allow_one else 1):
            v = ((u << 1) | b) & mask
            edges.append((u, v, b))
            if v not in seen:
                seen.add(v)
                states.append(v)
    h = dict.fromkeys(states, 0)
    for _ in states:
        changed = False
        for u, v, b in edges:
            if h[v] < h[u]+q*b-p:
                h[v] = h[u]+q*b-p
                changed = True
        if not changed:
            break
    # This is the certificate check, irrespective of how h was found.
    assert all(q*b-p <= h[v]-h[u] for u, v, b in edges)
    return p, q, len(states)


if __name__ == "__main__":
    A, B = [0,1,4,5,11,13], [0,1,2,6,10,13]
    assert differences(A) == differences(B)
    assert not progressions(A) and len(progressions(B)) == 2
    for t in range(1, 4):
        A_t = [0]
        B_t = [0]
        for _ in range(t):
            A_t = [27*x+a for x in A_t for a in A]
            B_t = [27*x+b for x in B_t for b in B]
        assert differences(A_t) == differences(B_t)
        assert not progressions(A_t)
        assert len(progressions(B_t)) == (10**t-6**t)//2
    print("Pair histogram and digit products: passed (t=1,2,3)")
    assert exhaustive_incidence(18) == 8
    print("All 262144 subsets: counts agree; r3(18)=8")
    for n, expected in [(18,8), (24,10), (30,12)]:
        assert extremal(n) == expected
        print(f"r3({n}) = {expected}")
    for D, word in enumerate(["101", "011", "11000110", "100001101",
                               "000110110", "011011000", "110100010",
                               "010001011", "1101100000"], 1):
        p, q, states = density_certificate(D, word)
        print(f"D={D}: exact density {p}/{q}, {states} reachable states")
