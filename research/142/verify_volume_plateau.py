"""Exact volume/guard checks and independent numerical witness checks."""
from cmath import exp
from fractions import Fraction as Q
from math import floor,pi


def plateau():
    checked=0
    overshoot=0
    for n in (7,9):
        for mask in range(1,1<<n):
            A={x for x in range(n) if mask>>x&1}
            states=[]
            for lo in range(n):
                for hi in range(lo,n):
                    C=set(range(lo,hi+1))
                    p=Q(len(C),n)
                    a=Q(len(C&A),len(A))
                    states.append((a*a/p,C,p,a))
            levels=[max((v for v in states if v[2]>=Q(1,4**j)),key=lambda v:v[0]) for j in range(5)]
            j=next(j for j in range(4) if levels[j+1][0]<=Q(81,64)*levels[j][0])
            _,K,P,W=levels[j]
            assert W>=P
            for _,C,p,a in states:
                if not C<=K:
                    continue
                if p/P>=Q(1,4):
                    assert (a/W)**2<=Q(81,64)*p/P
                    checked+=1
                else:
                    assert (a/W)**2<=Q(81,64)*min(Q(1),Q(1,4)+1/lenQ(K))
                    overshoot+=1
    print(f"Exact plateau comparisons: {checked}; below-floor strips: {overshoot}")


def lenQ(K):
    return Q(len(K))


def nonnested():
    n=20
    A={0,2,5,18,19}
    vals=[(Q(len(A & set(range(lo,hi+1)))**2,hi-lo+1),(lo,hi))
          for lo in range(n) for hi in range(lo,n)]
    assert max(vals)[1]==(18,19)
    assert max(v for v in vals if v[1][1]-v[1][0]+1>=5)[1]==(0,5)
    print("Two distinct exact maximizers at adjacent cardinality regimes")


def padded():
    cases=0
    for n in (2003,2203,2603,4001):
        for h in (1,2,3):
            for k in (5,9):
                R=n//9
                K={x%n for x in range(-R,R+1)}
                Kp={x%n for x in range(-R-2*h,R+2*h+1)}
                A={0,1,4,5}
                zeta=lambda x:exp(2j*pi*(k*x % n)/n)
                amp=abs(sum(map(zeta,A))/len(A)-sum(map(zeta,K))/len(K))
                delta=Q(floor(10000*amp)-1,10000)
                p=Q(len(Kp-K),len(K))
                if delta<=0 or p>delta/8:
                    continue
                alpha=Q(len(A),len(K))
                assert h*k*12<=n
                good=[]
                for z in Kp:
                    T={(z+u)%n for u in range(-h,h+1)}
                    if T<=Kp:
                        good.append(Q(len(A&T),len(T)))
                assert max(good)>=alpha*(1+delta/(8*(1+p)))
                cases+=1
    print(f"Outward padding with old A points: {cases} tested configurations")


if __name__=="__main__":
    plateau()
    nonnested()
    padded()
