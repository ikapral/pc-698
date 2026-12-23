"""Integer principal minors for all nonempty subsets of ten fixed triples."""
from pathlib import Path
from itertools import combinations
from math import isqrt
n=201;T=10**14;S=10**18
x=[list(map(int,r.split())) for r in Path('v19/pairs.txt').read_text().splitlines()]
w=[isqrt(r[0]*S) for r in x]
p=[[u*u for u in r[1:]] for r in x]
def dot(a,b):return sum(u*v for u,v in zip(a,b))
R=sorted((abs(3*w[i]-4*w[j]+w[k]),i,j,k) for i in range(20) for j in range(20) for k in range(99,n) if i!=j)
assert min(R[i+1][0]-R[i][0] for i in range(10))>40*10**6
D=[{i:3,j:-4,k:1} for _,i,j,k in R[:10]]
print('triples in order',[(i+1,j+1,k+1) for _,i,j,k in R[:10]])
ids=sorted(set().union(*D))
print('support size',len(ids))
assert len(ids)<=30
B={(i,j):3*(1 if i==j else 2)*T*dot(p[i],p[j])//(4*S*S*w[i]*w[j]) for i in ids for j in ids}
def matrix(shift):
    return [[sum(v*u*(B[i,j]-(shift if i==j else 0)) for i,v in a.items() for j,u in b.items()) for a in D] for b in D]
def minors(H):
    det={0:1}
    # fraction-free Bareiss elimination without pivoting, nonzero minors checked
    for m in range(1,1024):
        rows=[i for i in range(10) if m>>i&1]
        A=[[H[i][j] for j in rows] for i in rows];prev=1
        for k in range(len(rows)-1):
            pivot=A[k][k];assert pivot
            for i in range(k+1,len(rows)):
                for j in range(k+1,len(rows)):
                    val=A[i][j]*pivot-A[i][k]*A[k][j]
                    assert val%prev==0
                    A[i][j]=val//prev
            prev=pivot
        det[m]=A[-1][-1]
        assert det[m]!=0
    return det
def negatives(det,m):
    r=0
    while m:
        k=m-(1<<(m.bit_length()-1))
        r+=int(det[m]*det[k]<0)
        m=k
    return r
M=[[sum(v*b.get(i,0) for i,v in a.items()) for a in D] for b in D]
assert min(minors(M).values())>0
for h in (200000000,220000000):
    lo,hi=minors(matrix(-h)),minors(matrix(h))
    near=[m for m in range(1,1024) if negatives(hi,m)!=negatives(lo,m)]
    print('cut',h/T,'subsets meeting interval',len(near),'masks',near[:10])
    if h==200000000:
        assert not near
        print('negative counts first 5,6,10',*[negatives(lo,m) for m in [31,63,1023]])
    else:assert sum(1<<(j-1) for j in [3,4,5,7,8]) in near
print('ALL SUBSET TESTS PASSED')
