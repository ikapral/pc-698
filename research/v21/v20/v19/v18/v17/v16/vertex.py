"""Rigorous real enclosures by integer fixed-point intervals. No float in comparisons."""
from math import isqrt
from itertools import product
S=10**50
class I:
    def __init__(self,l,h=None):
        self.l=l;self.h=l if h is None else h
        assert self.l<=self.h
    def __add__(x,y):
        y=iv(y);return I(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __neg__(x):return I(-x.h,-x.l)
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        y=iv(y);v=[a*b for a in (x.l,x.h) for b in (y.l,y.h)]
        return I(min(v)//S,-((-max(v))//S))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=iv(y);assert y.l*y.h>0
        return x*I(S*S//y.h,-((-S*S)//y.l))
    def sqrt(x):return I(isqrt(x.l*S),isqrt(x.h*S)+1)
    def __repr__(x):
        def fmt(n):return ("-" if n<0 else "")+str(abs(n)//10**12)+"."+str(abs(n)%10**12).zfill(12)
        return "["+fmt(x.l*10**12//S)+","+fmt(-((-x.h*10**12)//S))+"]"
def iv(n):
    if isinstance(n,I):return n
    assert isinstance(n,int);return I(n*S)
M=iv(1499)/1000;m=iv(131)/100
z=5*(M+m);disc=(z*z-84*M*m).sqrt()
a=((z-disc)/(2*M*m)).sqrt()
c=((z+disc)/(2*M*m)).sqrt()
b=(3*a+c)/4
r=((5-M*b*b)*(5-m*b*b)).sqrt()/2
print("squared frequencies a,b,c",a*a,b*b,c*c,"cos k",r)
assert (c*c*100).l>501*S and (b*b*100).h<275*S and (a*a*100).h<275*S and 0<r.l<r.h<S
# Coefficients in physical displacements, first component normalized to unity.
def vec(w,cs): return (iv(1),(5-M*w*w)/(2*cs))
def sources(v):
    out=[iv(0),iv(0)]
    for i in U:
        for j in U:
            k=tuple(vi-ii-ji for vi,ii,ji in zip(v,i,j))
            if k not in U:continue
            for s in [0,1]:out[s]+=U[i][s]*U[j][s]*U[k][s]
    return out
U={(1,0,0):vec(b,r),(0,1,0):vec(b,r),(0,0,1):vec(a,iv(1))}
for degree in [3,5]:
    for v in product(range(3),range(3),range(4)):
        if sum(v)!=degree:continue
        x,y=sources(v);p,q,h=v;w=(p+q)*b-h*a
        cs=[iv(1),r,2*r*r-1][abs(p-q)]
        A=5-M*w*w;B=5-m*w*w;D=A*B-4*cs*cs
        print(v,"det",D)
        U[v]=(-(B*x+2*cs*y)/D,-(2*cs*x+A*y)/D)
x,y=sources((2,2,3));e,f=vec(c,iv(1))
V=-(x*e+y*f);print("seventh degree forcing projected on upper vector",V)
assert V.l*10**12>=779190913842477*S and V.h*10**12<=779190913842478*S
