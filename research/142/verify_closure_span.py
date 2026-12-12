"""Exact nearest-representation and shifted endpoint-block tests for #142."""
from itertools import combinations
from math import comb
from fractions import Fraction as Q
from random import Random


def closure(B):
    return set(B) | {(x+y)//2 for x,y in combinations(B,2)}


def check(B,M,L=Q(1)):
    B=sorted(B);b=len(B);assert b>=2 and all(x%2==B[0]%2 for x in B)
    assert 1<=B[0]<=B[-1]<=M
    near={}; reps={}
    for i,j in combinations(range(b),2):
        m=(B[i]+B[j])//2;assert m not in B
        reps.setdefault(m,[]).append((i,j))
        if m not in near or j-i<near[m][1]-near[m][0]:near[m]=(i,j)
    for m,rs in reps.items():
        i,j=near[m];assert all(u<=i<j<=v for u,v in rs)
    for i in range(b):
        for j in range(i+1,b+1):
            assert closure(B[i:j])==set(B[i:j])|{m for m,(u,v) in near.items() if i<=u<v<j}
    D0=M-b-len(near);assert D0>=0
    rows=passes=0
    for h in range(1,b+1):
        defect=boundaries=Q(0);best=None
        for shift in range(h):
            blocks={}
            for i,x in enumerate(B):blocks.setdefault((i+shift)//h,[]).append(x)
            cells=[closure(C) for C in blocks.values()]
            assert sum(map(len,cells))==len(set.union(*cells))
            D=M-sum(map(len,cells));k=len(cells);defect+=D;boundaries+=k-1
            scores=[Q(M*(len(C)-1),b-1)-Q(b-len(C),L)-len(S) for C,S in zip(blocks.values(),cells)]
            assert sum(scores)==D-(k-1)*(Q(M,b-1)+Q(b,L))
            if best is None or max(scores)>best:best=max(scores)
        span_sum=sum(min(h,j-i) for i,j in near.values())
        assert defect/h==D0+Q(span_sum,h)
        assert boundaries/h==Q(b-1,h)
        cert=h*D0+span_sum>M+Q(b*(b-1),L)
        if cert:assert best>0;passes+=1
        rows+=1
    n=len(near)
    # Count of labels with small minimum span is bounded by actual endpoint pairs.
    for h in range(1,b+1):
        cnt=sum(j-i<=h for i,j in near.values())
        assert cnt<=h*b-h*(h+1)//2 if h<b else cnt<=b*(b-1)//2
        S=sum(min(h,j-i) for i,j in near.values())
        assert S>=h*n-b*h*(h-1)//2
    return D0,sum(j-i for i,j in near.values()),rows,passes


def run():
    # Four-point neutral obstruction at price one.
    print('neutral',check([1,3,7,9],9))
    for d in range(2,9):
        B=[1+2*sum(3**j for j in range(d) if m>>j&1) for m in range(1<<d)]
        # Avoid cubic interval checks for large d in the exhaustive routine.
        if d<=5:print('ternary',d,check(B,3**d))
        else:
            B.sort();near={}
            for i,j in combinations(range(len(B)),2):
                m=(B[i]+B[j])//2;near[m]=min(near.get(m,j-i),j-i)
            S=sum(near.values());b=len(B);M=3**d
            # Exact formula for ternary nearest pair rank differences: the
            # highest differing bit must be opposed by every lower differing bit.
            expected=0
            for mask in range(1,1<<d):
                hi=mask.bit_length()-1;expected+=(2**hi-(mask-2**hi))*2**(d-mask.bit_count())
            assert S==expected==(2**(d-1)+1)*3**(d-1)-2**(d-1) and len(near)==M-b
            print('ternary',d,'span sum',S,'price-one threshold',M+b*(b-1),'certificate',S>M+b*(b-1))
    rng=Random(142);states=rows=passes=0; failures=[]
    for _ in range(500):
        M=rng.randrange(9,180,2);B=[]
        for x in rng.sample(list(range(1,M+1,2)),(M+1)//2):
            if rng.randrange(2) and all((u+v)!=2*w for u,v,w in __import__('itertools').permutations(B+[x],3)):
                B.append(x)
            if len(B)>=12:break
        if len(B)<2:continue
        D,S,R,P=check(B,M);states+=1;rows+=R;passes+=P
        if not P and len(B)>=5:failures.append((M,sorted(B),D,S))
    print('states, profile rows, passing',states,rows,passes)
    print('nonpassing example',failures[:1])


def fixed_deletion(B):
    B=sorted(B);b=len(B);M=len(closure(B));pairs={}
    for i,j in combinations(range(b),2):
        pairs.setdefault((B[i]+B[j])//2,[]).append((i,j))
    assert all(len({i for e in es for i in e})==2*len(es) for es in pairs.values())
    rows=passing=0
    for d in range(1,b-1):
        h=b-d;total=comb(b,d)
        expected=Q(0)
        for es in pairs.values():
            k=len(es)
            expected+=Q(sum((-1)**j*comb(k,j)*comb(b-2*j,d) for j in range(k+1)),total)
        vals=[];scores=[]
        for D in combinations(B,d):
            C=set(B)-set(D);lost=M-len(closure(C))-d
            vals.append(lost)
            scores.append(Q(M*(h-1),b-1)-d-len(closure(C)))
            assert lost<=sum(len(es)<=d for es in pairs.values())
        assert Q(sum(vals),total)==expected
        assert Q(sum(scores),total)==expected-d*Q(M,b-1)
        if expected>d*Q(M,b-1):assert max(scores)>0;passing+=1
        rows+=1
    return rows,passing


def deletion_tests():
    # All proper consecutive closures fail; a nonconsecutive closure succeeds.
    B=[3,5,11,15,21,29,33,35];b=len(B);M=len(closure(B))
    score=lambda C:Q(M*(len(C)-1),b-1)-(b-len(C))-len(closure(C))
    C=[5,11,15,21,29,35]
    assert M==29 and max(score(B[i:i+h]) for h in range(2,b) for i in range(b-h+1))==Q(-1,7)
    assert score(C)==Q(5,7)
    print('consecutive obstruction, correlated rescue',B,M,sorted(C),score(C))
    rng=Random(3142);rows=passing=states=0
    for _ in range(150):
        B=[]
        for x in rng.sample(range(1,61,2),30):
            C=B+[x]
            if all((u+v)//2 not in C for u,v in combinations(C,2)):B.append(x)
            if len(B)>=9:break
        if len(B)<3:continue
        r,p=fixed_deletion(B);rows+=r;passing+=p;states+=1
    print('fixed-size deletion states, rows, passing',states,rows,passing)
    # Exact large-d obstruction to every deletion of <= 2^(d/10) endpoints.
    assert 9*Q(10,9)**10<Q(3,2)**10
    for d in (100,200,500,1000):
        b=2**d;M=3**d;h=d//10+1
        assert sum(comb(d,i) for i in range(1,h+1))<Q(M,b-1)-1
    print('large ternary local-deletion bounds verified at d=100,200,500,1000')


if __name__=='__main__':run();deletion_tests()
