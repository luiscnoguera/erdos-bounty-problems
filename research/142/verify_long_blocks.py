"""Finite diagnostics: deterministic Isolated Fourier modes and relative budgets."""
import numpy as np
from fractions import Fraction as Q


def seed(p):
    # Digit shell, intervals in the first half; no carry.
    b=8; d=2
    while b**(d+1)<=p//2:
        d+=1
    best={}
    for x in range(min(p//2,b**d)):
        digs=[x//b**j%b for j in range(d)]
        if max(digs)>=b//2:
            continue
        best.setdefault(sum(y*y for y in digs),[]).append(x)
    A=max(best.values(),key=len)
    assert all((2*y-x)%p not in set(A) for x in A for y in A if x!=y)
    return A


def one_axis(A,p,n,dilate):
    S={a*dilate%p for a in A}
    weights=np.zeros(2*p,dtype=int)
    weights[list(S)]=1
    weights[p:]=weights[:p]
    prefix=np.r_[0,np.cumsum(weights)]
    s=int(np.argmax(prefix[n:n+p]-prefix[:p]))
    data=weights[s:s+n].astype(float)
    return data,np.fft.fft(data,p)/n


def resonance_experiment():
    p=10007; n=(p-1)//2; D=3
    A=seed(p)
    grid=np.arange(p)
    resonant=np.zeros(p,dtype=bool)
    for d in range(1,D+1):
        v=(d*grid)%p
        resonant |= np.minimum(v,p-v)*n<=d*p
    window=np.fft.fft(np.ones(n),p)/n
    axes=[one_axis(A,p,n,1+(813*i)% (p-1)) for i in range(35)]
    hot=[np.r_[0,np.argsort(np.abs(fx))[-20:]] for _,fx in axes]
    best=None
    for i,(x,fx) in enumerate(axes):
        for j,(y,fy) in enumerate(axes):
            alpha=x.mean()*y.mean()
            ii,jj=hot[i],hot[j]
            all_peak=float(np.max(np.abs(np.outer(fx[ii],fy[jj])-alpha*np.outer(window[ii],window[jj]))))
            short_peak=float(np.max(np.abs(np.outer(fx[resonant],fy[resonant])-alpha*np.outer(window[resonant],window[resonant]))))
            ratio=short_peak/all_peak
            if best is None or ratio<best[0]: best=(ratio,alpha,all_peak,short_peak)
    assert best[0]<0.8
    print("Finite grid-mode diagnostic (not universal asymptotic proof):",
          "short/probed, alpha, probed peak, short peak =",best)


def budget_check():
    # Exact weighted-density variance identity, with a discarded tail.
    f=list(map(Q,[1,0,1,1,0,0,1,0]))
    alpha=sum(f)/len(f)
    P=[[0,1],[2,3],[4,5]]
    retained={i for block in P for i in block}
    a=[alpha]*len(f)
    for C in P:
        for i in C:
            a[i]=sum(f[j] for j in C)/len(C)
    tau=1-Q(len(retained),len(f))
    mu=sum(a)/len(a)
    V=sum((v-alpha)**2 for v in a)/len(a)
    assert abs(mu-alpha)<=tau
    Delta=max(a)-alpha
    assert V<=Delta*(alpha+tau)+alpha*tau



def multimode_check():
    rng=np.random.default_rng(142)
    N,d,K=48,5,4
    x=np.arange(N)
    f=(rng.random(N)<.36).astype(float)
    alpha=f.mean()
    h=f-alpha
    phase=np.array([.2,.4,.6])+np.array([1,-2,1])*1e-4
    chi=np.exp(2j*np.pi*np.outer(phase,x))
    proj=np.zeros(N)
    kept=0
    for r in range(d):
        chain=np.arange(r,N,d)
        for j in range(0,len(chain)-K+1,K):
            C=chain[j:j+K]
            proj[C]=h[C].mean()
            kept+=len(C)
    E=np.linalg.norm(chi.conj()@h/N)
    lam=np.linalg.eigvalsh(chi@chi.conj().T/N)[-1]
    tau=1-kept/N
    eta=max(abs(d*phase-np.rint(d*phase)))
    err=4*np.pi*K*eta*np.abs(h).mean()+tau
    V=(proj@proj)/N
    assert V+1e-10>=max(E-len(phase)**.5*err,0)**2/lam
    assert V<=max(proj.max(),0)*(alpha+tau)+alpha*tau+1e-10


def exact_grid_witness():
    from math import factorial
    from functools import cache
    p,n=1021,510
    X=[0,14,46,56,84,94,107,126,128,147,159,170,197,208,239,254,
       260,264,296,317,334,355,367,378,386,397,409,430,447,468,500,504]
    assert not any(2*y-x in X for x in X for y in X if x<y)
    def atan_series(b):
        s=sum((-1)**j*Q(1,(2*j+1)*b**(2*j+1)) for j in range(12))
        return s,s+Q(1,25*b**25)
    u,v=atan_series(5); w,z=atan_series(239)
    lo,hi=16*u-4*z,16*v-4*w
    PI=Q(3141592653589793,10**15)
    assert PI-Q(1,10**15)<lo<=hi<PI+Q(1,10**15)
    assert Q(4**41,factorial(41))<Q(1,10**15)
    @cache
    def phase(r):
        if r>p//2: r-=p
        x=-2*PI*r/p
        terms=[Q(1)]
        for j in range(1,41): terms.append(terms[-1]*x/j)
        return (sum((-1)**(j//2)*terms[j] for j in range(0,41,2)),
                sum((-1)**(j//2)*terms[j] for j in range(1,40,2)))
    def coeff(pts,k):
        T=[phase(k*x%p) for x in pts]
        return tuple(sum(z[i] for z in T)/n for i in (0,1))
    def prod(a,b):
        return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    modes=(-2,-1,0,1,2)
    alpha=Q(len(X),n)**2
    A={k:coeff(X,k) for k in modes}
    U={k:coeff(range(n),k) for k in modes}
    delta=Q(2,10**15)
    assert alpha**2/4>16*delta
    for k in modes:
        for l in modes:
            AA=prod(A[k],A[l]); UU=prod(U[k],U[l])
            z=tuple(x-alpha*y for x,y in zip(AA,UU))
            assert sum(x*x for x in z)<(alpha**2/4-16*delta)**2
    print("All 25 d_i=1 grid-resonant pairs rigorously below alpha^2/4.")



def sharp_convex_carrier():
    S={0}
    for d in range(1,7):
        S={x+u*4**(d-1) for x in S for u in (0,1)}
        N=4**d
        triples=sum((2*y-x)%N in S for x in S for y in S)
        assert triples==len(S) and triples*2**d==len(S)**2
    # Check modular count for some even and odd ambient parameters.
    rng=np.random.default_rng(143)
    for N in (15,16,31,32):
        for _ in range(25):
            d=3
            eta=rng.integers(0,N,size=d)
            cuts=rng.integers(N//3,N+1,size=d)
            K={x for x in range(N) if all((int(a)*x)%N<int(c) for a,c in zip(eta,cuts))}
            C=sum((2*y-x)%N in K for x in K for y in K)
            assert C*2**d>=len(K)**2
    print("Convex midpoint count: verified equality examples and odd/even ambient tests")


if __name__=="__main__":
    budget_check()
    multimode_check()
    resonance_experiment()
    exact_grid_witness()
    sharp_convex_carrier()
