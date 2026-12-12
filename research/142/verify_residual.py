"""Exact arithmetic checks for a signed boundary defect and an affine box."""
from fractions import Fraction as Q
from itertools import product


def triads(f):
    n=len(f)
    return sum(f[x]*f[(x+d)%n]*f[(x+2*d)%n]
               for x in range(n) for d in range(n))/(n*n)


def boundary_example():
    A={0,1,6}
    f=[Q(x in A) for x in range(8)]
    g=[(f[x%4]+f[x%4+4])/2 for x in range(8)]
    h=[u-v for u,v in zip(f,g)]
    assert triads(f)==Q(3,64) and triads(g)==Q(7,128)
    assert triads(h)==0
    mix=sum(h[x]*g[(x+d)%8]*h[(x+2*d)%8]
            for x in range(8) for d in range(8))/64
    assert mix==-Q(1,128)


def larger_boundary():
    L=256; C={0,1,3,4}
    left=C|{c+3*L//4 for c in C}
    target=[2*y-x for x in C for y in left if y>=3*L//4]
    z=max(range(L),key=lambda z:sum((v-L-z)%L in C for v in target))
    right={L+(v+z)%L for v in C}
    M=8*L; S=left|{x+M for x in right}; N=2*M
    assert all((2*y-x)%N not in S for x,y in product(S,repeat=2) if x!=y)
    projected=left|right
    T_B=sum((2*y-x)%M in projected for x,y in product(projected,repeat=2))
    T_g=Q(T_B,8*M*M)
    a=Q(len(S),N)
    assert T_g>=Q(8,27)*a**3


def no_carry_box():
    dx,dy,B=2,3,47
    grid=list(product(range(5),range(4)))
    enc=lambda x: 17+dx*x[0]+B*dy*x[1]
    assert len({enc(x) for x in grid})==len(grid)
    for x,y,z in product(grid,repeat=3):
        assert (enc(x)+enc(z)==2*enc(y)) == all(a+c==2*b for a,b,c in zip(x,y,z))


def energy_split():
    f=list(map(Q,[0,1,1,0,1,0,0,0]))
    g=[sum(f)/len(f)]*len(f)
    cells=([0,2,4,6],[1,3,5,7])
    gp=f[:]
    for S in cells:
        value=sum(f[i] for i in S)/len(S)
        for i in S: gp[i]=value
    assert sum(x*x for x in gp)-sum(x*x for x in g)==sum((x-y)**2 for x,y in zip(g,gp))


if __name__ == "__main__":
    boundary_example()
    larger_boundary()
    no_carry_box()
    energy_split()
    print("Exact signed boundary, tagged lift, no-carry product and energy tests passed")
