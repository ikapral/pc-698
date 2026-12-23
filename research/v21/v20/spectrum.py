"""Propose approximate eigenbases. The verification stage uses only Python integers."""
from pathlib import Path
from math import isqrt
import sys
n=201
S=10**18
T=10**14
ids=list(range(20))+list(range(99,n))
x=[list(map(int,r.split())) for r in Path('v19/pairs.txt').read_text().splitlines()]
w=[isqrt(r[0]*S) for r in x]
p=[[u*u for u in r[1:]] for r in x]
def dot(a,b):return sum(u*v for u,v in zip(a,b))
def entries():
    a=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            a[i][j]=a[j][i]=3*(1 if i==j else 2)*T*dot(p[i],p[j])//(4*S*S*w[i]*w[j])
    return a
def project(A):
    m=len(A);s=list(map(sum,A));total=sum(s)
    return [[(m*m*A[i][j]-m*(s[i]+s[j])+total)//(m*m) for j in range(m)] for i in range(m)]
B=entries()
C=project([[B[i][j] for j in ids] for i in ids])
def save(name,A):
    import numpy as np
    y,X=np.linalg.eigh(np.array(A,dtype=float)/T)
    Path(name+'.txt').write_text(''.join(' '.join(str(round(t*T)) for t in [a,*b])+'\n' for a,b in zip(y,X.T)))
def check(name,A,cut,neg,pos):
    r=[list(map(int,l.split())) for l in Path(name+'.txt').read_text().splitlines()]
    m=len(A)
    assert len(r)==m and all(len(row)==m+1 for row in r)
    U=[v[1:] for v in r];e=[v[0] for v in r]
    assert max(map(abs,e))<T
    # Euclidean matrix error bounded by Frobenius norm
    a=sum((dot(v,u)-T*T*(i==j))**2 for i,v in enumerate(U) for j,u in enumerate(U))
    b=sum((dot(v,u)-d*v[j])**2 for d,v in zip(e,U) for j,u in enumerate(A))
    assert a*10**18<T**4 and b*10**18<T**4
    assert sum(t < -cut for t in e)==neg and sum(t>cut for t in e)==pos
    if m==122:assert sum(abs(t)<10**5 for t in e)==1
    print(name,'negative',neg,'positive',pos,'next abs',min(abs(t) for t in e if abs(t)>cut)/T)
    print('orthogonality and residual upper bounds',(1+isqrt(a))/T**2,(1+isqrt(b))/T**2)
if '--propose' in sys.argv:
    save('full',B);save('restricted',C)
check('full',B,19*10**8,106,95)
check('restricted',C,177*10**8,89,32)
print('INTEGER CHECKS PASSED')

