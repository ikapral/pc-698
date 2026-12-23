"""Integer proof using proposed physical quasimodes and approximate inverse.
Run witness.py first. Only --propose requires numpy and scipy."""
from pathlib import Path
import sys
from math import isqrt
from witness import I,iv,S,masses
n=201;T=10**18
def proposed(X):
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    m=np.array([v.l/S for v in X])
    l,U=eigh_tridiagonal(5/m,-1/np.sqrt(m[:-1]*m[1:]),lapack_driver='stev')
    f=U.T/np.sqrt(m)
    A=np.linalg.inv(U.T**2)
    def row(v):return ' '.join(str(round(float(x)*T)) for x in v)
    Path('pairs.txt').write_text('\n'.join(row([y,*u]) for y,u in zip(l,f))+'\n')
    Path('inverse.txt').write_text('\n'.join(row(r) for r in A)+'\n')
def rows(name):return [list(map(int,r.split())) for r in Path(name).read_text().splitlines()]
br=rows('brackets.txt')
X=masses(I(br[0][0],br[1][0]),iv(1))
if '--propose' in sys.argv:proposed(X)
pairs=rows('pairs.txt');Y=rows('inverse.txt')
assert len(pairs)==len(Y)==n and all(len(r)==n+1 for r in pairs) and all(len(r)==n for r in Y)
# enclose all masses by nearest integer /T within 2/T
M=[x.l*T//S for x in X]
assert all(m*S<=x.l*T<=x.h*T<=(m+2)*S and m>T//2 for x,m in zip(X,M))
lam=[r[0] for r in pairs]
assert min(y-x for x,y in zip(lam,lam[1:]))>5*10**13 # gap > 5e-5
assert lam[0]>2*T and lam[-1]<14*T
P=[];maxres=0
for y,*v in pairs:
    sq=[x*x*m for x,m in zip(v,M)]
    P.append([x//(T*T) for x in sq]) # floor of approximation times T
    assert abs(sum(sq)-T**3)+2*sum(x*x for x in v)<T**3//10**12
    z=[0]+v+[0]
    a=[abs((5*x-z[i]-z[i+2])*T*T-y*m*x)+2*y*abs(x) for i,(m,x) in enumerate(zip(M,v))]
    # ||M^-1/2(K-lambda M)v|| < 10^-12
    res=2*sum(x*x for x in a)
    maxres=max(res,maxres)
    assert res<T**6//10**24
print("mass-weighted residual upper bound",(isqrt(maxres)+1)/T**3)
# Each unit mass eigenvector within 1e-7 in weighted Euclidean norm up to sign, see notes.
# Row sum error in squared matrix is <=3e-7.
cols=list(zip(*P));R=0
for i,y in enumerate(Y):
    R=max(R,sum(abs(sum(a*b for a,b in zip(y,c))-(T*T if i==j else 0)) for j,c in enumerate(cols)))
W=max(sum(map(abs,r)) for r in Y)
assert 10**7*R+3*W*T<10**7*T*T
print("inverse norm",W/T,"residual",R/T**2,"Neumann bound",(R+3*W*T//10**7)/(T*T))
# (F_i^2)_x approximated in l1 within 6e-7; sup norm <=2.1, so Cij error <3e-6.
J=[0,17,126];d=[3,-4,1]
L=[I((x-2*10**6)*S//T,(x+2*10**6)*S//T) for x in lam]
om=[x.sqrt() for x in L]
def B(i,j):
    prod=sum((x*y)**2 for x,y in zip(pairs[i][1:],pairs[j][1:]))
    v=prod*S//T**4
    cij=I(v-3*S//10**6,v+3*S//10**6)
    return 3*(1 if i==j else 2)*cij/(4*om[i]*om[j])
shift=sum(s*B(i,j)*201/(20*om[j]) for i,s in zip(J,d) for j in range(20))
twist=sum(s*r*B(i,j) for i,s in zip(J,d) for j,r in zip(J,d))
print("shift",shift,"twist",twist)
assert shift.l>0 and twist.h<0
print("VERIFIED")

