"""Independent fixed-point integer interval certificate for the 57-site alternating chain.
Uses only Python's standard library. In the reviews directory run python -B certify57.py.
Two cosines are certified by isolating roots of sin(58*k)/sin(k).
"""
from math import isqrt,cos,pi
P=210
S=10**P
class I:
 def __init__(self,l,h=None):
    self.l=l;self.h=l if h is None else h
    assert self.l<=self.h
 def __neg__(a):return I(-a.h,-a.l)
 def __add__(a,b):
    b=iv(b);return I(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __sub__(a,b):return a+(-b)
 def __rsub__(a,b):return b+(-a)
 def __mul__(a,b):
    b=iv(b)
    v=[s*t for s in (a.l,a.h) for t in (b.l,b.h)]
    return I(min(v)//S,-((-max(v))//S))
 __rmul__=__mul__
 def __truediv__(a,b):
    b=iv(b);assert b.l*b.h>0
    return a*I(S*S//b.h,-((-S*S)//b.l))
 def sqrt(a):return I(isqrt(a.l*S),isqrt(a.h*S)+1)
 def __repr__(a):
    def f(i):return ('-' if i<0 else '')+str(abs(i)//10**15)+'.'+str(abs(i)%10**15).zfill(15)
    return '['+f(a.l*10**15//S)+','+f(-((-a.h*10**15)//S))+']'
 def sign(a):
    assert a.l*a.h>0
    return 1 if a.l>0 else -1
def iv(x):return x if isinstance(x,I) else I(x*S)
def bis(f,l,h):
    s=f(I(l)).sign();assert s*f(I(h)).sign()<0
    while h-l>(10**125 if f.__name__=='delta' else 10**80):
        m=(l+h)//2
        if f(I(m)).sign()==s:l=m
        else:h=m
    return I(l,h)
def sinvec(c):
    # sin(n*k)/sin(k)
    x=[I(0),iv(1)]
    for i in range(57):x.append(2*c*x[-1]-x[-2])
    return x
# The 57 disjoint sign changes exhaust a degree-57 polynomial. Floating
# point is used only to propose the starting brackets.
def f(c):return sinvec(c)[-1]
centers=[int(cos(j*pi/58)*S) for j in range(1,58)]
B=S//10**8
assert all(x-y>2*B for x,y in zip(centers,centers[1:]))
for x in centers:assert f(I(x-B)).sign()*f(I(x+B)).sign()<0
def root(j):
    x=centers[j-1];return bis(f,x-B,x+B)
x,y=root(1),root(18)
print('cosines',x,y)
M=iv(1499)/1000
def pair(z,t):
    b=5*(M+t)
    D=(b*b-4*M*t*(25-4*z*z)).sqrt()
    return [((b+s*D)/(2*M*t)).sqrt() for s in (-1,1)]
def delta(t):
    a,c=pair(x,t)
    return 4*pair(y,t)[0]-3*a-c
m=bis(delta,130*S//100,131*S//100)
a,c=pair(x,m);b=pair(y,m)[0]
print('mass',m,'squared frequencies',a*a,b*b,c*c)
assert (a*a).h*100<275*S and (b*b).h*100<275*S and (c*c).l*100>501*S
def vec(z,w):
    r=(5-M*w*w)/(2*z)
    return [p*(r if j%2==0 else 1) for j,p in enumerate(sinvec(z)[1:58],1)]
mass=[M,m]*28+[M]
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def unit(z,w):
    x=vec(z,w);norm=dot(x,[r*v for r,v in zip(mass,x)]).sqrt()
    return [p/norm for p in x],norm*(1-z*z).sqrt()
A,na=unit(x,a);C,nc=unit(x,c);B,nb=unit(y,b)
def dw(w,v):return -w*dot(v[1::2],v[1::2])/2
gradient=4*dw(b,B)-3*dw(a,A)-dw(c,C)
print('gradient',gradient)
assert gradient.l>0
def solve(w,f):
    diag=[5-l*w*w for l in mass]
    # LDL^t elimination for -f. Check each scalar pivot before division.
    h=[diag[0]];rhs=[-f[0]]
    for d,v in zip(diag[1:],f[1:]):
        h.append(d-iv(1)/h[-1])
        rhs.append(-v+rhs[-1]/h[-2])
    out=[]
    r=iv(0)
    for d,z in zip(h[::-1],rhs[::-1]):
        r=(z+r)/d
        out.append(r)
    return out[::-1]
# Combine equal ordered subtrees by their multiplicities. In the third order forcing tree either
# one internal child of degree five occurs or two cubic ones.
from itertools import product
from functools import lru_cache
@lru_cache(None)
def modes(p,q):
    if (p,q)==(1,0):return B
    if (p,q)==(0,1):return A
    R=src(p,q)
    return solve(p*b-q*a,R)
def src(p,q):
    n=p+q
    shapes={3:[(1,1,1,1)],5:[(1,1,3,3)],7:[(1,1,5,3),(1,3,3,3)]}
    result=[iv(0) for _ in range(57)]
    for i,j,k,t in shapes[n]:
        for u,v in product(range(i+1),range(j+1)):
            w=p-u-v
            if not 0<=w<=k:continue
            X,Y,Z=modes(u,i-u),modes(v,j-v),modes(w,k-w)
            result=[r+t*x*y*z for r,x,y,z in zip(result,X,Y,Z)]
    return result
V=-dot(C,src(4,3))
raw=V*na*na*na*nb*nb*nb*nb*nc
print('normalized',V,'raw',raw)
assert V.l>0 and raw.l*10**5>57427690*S and raw.h*10**5<57427692*S
print('boundary residual lower bound b for any admissible neighbors',
      ((B[0]*B[0]+B[-1]*B[-1])*2/3).sqrt())
print('boundary residual lower bound c for any admissible neighbors',
      ((C[0]*C[0]+C[-1]*C[-1])*2/3).sqrt())

