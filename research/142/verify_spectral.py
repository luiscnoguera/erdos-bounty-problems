"""Check Fourier identities numerically and progression witnesses exactly."""
from cmath import exp, pi
from fractions import Fraction
from math import cos
from random import Random


def ft(xs,k):
    n=len(xs)
    return sum(v*exp(-2j*pi*(k*i%n)/n) for i,v in enumerate(xs))/n


def exact_centered_identifiability():
    from math import gcd
    for n in range(2,11):
        seen={}
        for s in range(1,(1<<n)-1):
            m=s.bit_count()
            if n<=m*gcd(n,m): continue
            a=[n*((s>>i)&1)-m for i in range(n)]
            key=(m,tuple(sum(a[i]*a[i+d] for i in range(n-d)) for d in range(n)))
            reflected=sum(((s>>i)&1)<<(n-1-i) for i in range(n))
            canonical=min(s,reflected)
            assert seen.setdefault(key,canonical)==canonical


def alias_check():
    R=Random(142)
    N=64
    f=[R.randint(0,1) for _ in range(N)]
    root=[ft(f,k) for k in range(N)]
    for q in (1,2,4,8,16):
        m=N//q
        child=[[ft(f[r::q],k) for k in range(m)] for r in range(q)]
        for k in range(m):
            for r in range(q):
                pred=sum(root[k+m*a]*exp(2j*pi*((k+m*a)*r%N)/N) for a in range(q))
                assert abs(pred-child[r][k])<1e-10
            got=sum(abs(child[r][k])**2 for r in range(q))/q
            want=sum(abs(root[k+m*a])**2 for a in range(q))
            assert abs(got-want)<1e-10


def finite_parabola(t):
    K=2**t; Q=2**(t+1); N=2**(3*t+4)
    A={x+Q*x*x for x in range(K)}
    assert max(A)<N//8
    assert all(2*y-x not in A for x in A for y in A if x<y)
    alpha=K/N
    for j in range(t+1):
        m=2**j; L=N//m
        fibers=[[(x-r)//m for x in A if x%m==r] for r in range(m)]
        assert all(len(a)==K//m for a in fibers)
        root=abs(sum(exp(-2j*pi*x/N) for x in A)/N)**2
        energy=sum(abs(sum(exp(-2j*pi*x/L) for x in a)/L)**2
                   for a in fibers)/m
        assert energy<=alpha**2+1e-13
        assert root>=cos(pi/8)**2*energy-1e-13


def centered_repeat():
    A=[0]
    for t in range(1,9):
        A=[x+d*4**(t-1) for x in A for d in (0,1)]
        if t<2: continue
        M=4**t
        L=(M+2)//3
        # Divide the centered coefficient by the density alpha.
        g=sum(exp(-2j*pi*x/M) for x in A)/len(A)
        u=sum(exp(-2j*pi*x/M) for x in range(L))/L
        assert abs(g-u)>=Fraction(3,64)
        S=set(A)
        assert all(2*y-x not in S for x in A for y in A if x<y)


def interpolation():
    for T in (8,16,32):
        g=[(i**3%7)-3 for i in range(T)]
        native=[ft(g,k) for k in range(T)]
        for xi in range(1,2*T,2):
            ker=[sum(exp(2j*pi*(k-xi/2)*j/T) for j in range(T))/T for k in range(T)]
            want=ft(g+[0]*T,xi)
            assert abs(want-sum(a*b for a,b in zip(native,ker))/2)<1e-10
            assert abs(sum(abs(b)**2 for b in ker)-1)<1e-10
            for r in range(1,T//2):
                tail=sum(abs(b)**2 for k,b in enumerate(ker)
                         if min((k-xi/2)%T,(xi/2-k)%T)>r)
                assert tail<=2/r


if __name__=="__main__":
    exact_centered_identifiability()
    alias_check()
    for t in range(1,7): finite_parabola(t)
    centered_repeat()
    interpolation()
    print("Alias Parseval, exact AP-free witnesses, centered repeats and padding interpolation: passed")
