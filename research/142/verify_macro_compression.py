"""Exact rational tests for theta=1/2, angular weights 1."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def intervals(values):
    return [(values[i],values[j]) for i in range(len(values)) for j in range(i,len(values))]


def optimize(points,A,floors):
    axes=[sorted({p[i] for p in points}) for i in range(len(floors))]
    dims=len(axes)
    states=[]
    for box in product(*(intervals(axis) for axis in axes)):
        C={p for p in points if all(lo<=p[i]<=hi for i,(lo,hi) in enumerate(box))}
        if not C&A:
            continue
        p=Q(len(C),len(points))
        q=Q(len(C&A),len(A))
        W=Q(1)
        for i,(lo,hi) in enumerate(box):
            W *= (axes[i][-1]-axes[i][0]+floors[i])/(hi-lo+floors[i])
        s=q*q*W*W/p # square of exp(score)
        states.append((s,C,box,p,q,W))
    score,C,box,p,q,W=max(states,key=lambda z:z[0])
    assert score>=1 and score==q*q*W*W/p
    assert q*W>=p                         # alpha* >= alpha0 / W
    alpha0=Q(len(A),len(points))
    assert p*W*W>=alpha0*alpha0            # exp(theta cost) <= W/alpha0
    n=0
    for _,D,test,r,a,V in states:
        if not all(lo<=x<=y<=hi for (lo,hi),(x,y) in zip(box,test)):
            continue
        w=Q(1)
        for i,((lo,hi),(x,y)) in enumerate(zip(box,test)):
            w*=(y-x+floors[i])/(hi-lo+floors[i])
        assert (a/q)**2 <= (r/p)*w*w
        n+=1
    return C,n


def exhaustive():
    n=9
    grid=[(Q(x,n),) for x in range(n)]
    points=set(grid)
    cases=0; checked=0
    for mask in range(1,1<<n):
        A={p for i,p in enumerate(grid) if mask>>i&1}
        for f in (Q(1,n),Q(1,2)):
            _,k=optimize(points,A,(f,))
            cases+=1
            checked+=k
    r=Random(42)
    grid=list(product((Q(x,3) for x in range(3)),(Q(y,5) for y in range(5))))
    for _ in range(60):
        K={p for p in grid if r.randrange(3)}
        A={p for p in K if r.randrange(2)}
        if not A:
            continue
        _,k=optimize(K,A,(Q(1,7),Q(1,11)))
        cases+=1
        checked+=k
    print(f"Macro selector: {cases} exact instances; {checked} nested comparisons")


def saturation():
    for n in (5,7,9,25,33):
        grid={ (Q(x,n),) for x in range(n)}
        A={(Q(0),),(Q(1,n),)}
        C,_=optimize(grid,A,(Q(1,n*n),))
        assert len(C)==1
    print("Microscopic-floor saturation verified on five AP-free inputs")


if __name__=="__main__":
    exhaustive()
    saturation()
