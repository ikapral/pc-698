"""Asymmetric 201-site witness based on v18. Proposal stage uses mpmath; verification uses Python integers only.
The integer interval class is adapted from reviews/certify57.py; no dependency on that program."""
from math import isqrt
from pathlib import Path
from functools import lru_cache
import sys
S=10**440
class I:
    def __init__(self,l,h=None):
        self.l=l; self.h=l if h is None else h
        assert type(l) is int and type(self.h) is int and self.l<=self.h
    def __neg__(a):return I(-a.h,-a.l)
    def __add__(a,b):
        b=iv(b);return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return iv(b)+(-a)
    def __mul__(a,b):
        b=iv(b);v=[l*r for l in (a.l,a.h) for r in (b.l,b.h)]
        return I(min(v)//S,-((-max(v))//S))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=iv(b);assert b.l*b.h>0
        return a*I(S*S//b.h,-((-S*S)//b.l))
    def sqrt(a):return I(isqrt(a.l*S),isqrt(a.h*S)+1)
    def __repr__(a):
        def f(i):return ('-' if i<0 else '')+str(abs(i)//10**14)+'.'+str(abs(i)%10**14).zfill(14)
        return '['+f(a.l*10**14//S)+','+f(-((-a.h*10**14)//S))+']'
def iv(x):return x if isinstance(x,I) else I(x*S)
def masses(t,one):
    side=[one*106/100]*65+[one*52/100]*7
    dx=[int(x) for x in Path('shifts.txt').read_text().split()]
    assert len(dx)==201
    return [x*39/40+one*d/10**8 for x,d in zip(side+[one*1499/1000,t]*28+[one*1499/1000]+side[::-1],dx)]
def char(l,X):
    prev=0;z=1
    for m in X:prev,z=z,(5-l*m)*z-prev
    return z
def propose():
    import mpmath as mp
    mp.mp.dps=320
    def eq(t,a,b,c):
        X=masses(t,mp.mpf(1))
        return char(a,X),char(b,X),char(c,X),4*mp.sqrt(b)-3*mp.sqrt(a)-mp.sqrt(c)
    vec=mp.findroot(eq,tuple(map(mp.mpf,Path('start.txt').read_text().split())),tol=mp.mpf('1e-275'),verify=False, maxsteps=30)
    print("approx",*[mp.nstr(x,20) for x in vec],flush=True)
    t0=int(vec[0]*10**230)
    rows=[]
    for h in [-1,2]:
        t=(t0+h)*10**210
        X=masses(mp.mpf(t)/S,mp.mpf(1))
        row=[t]
        for x in list(vec)[1:]:
            for it in range(3):
                x-=char(x,X)/mp.diff(lambda z:char(z,X),x)
            row.append(int(x*10**250)*10**190)
        rows.append(' '.join(map(str,row)))
    Path('brackets.txt').write_text('\n'.join(rows)+'\n')
def inertia(l,X):
    # signs of leading principal minors, including the empty determinant
    prev=iv(0);z=iv(1);cnt=0
    for m in X:
        prev,z=z,(5-l*m)*z-prev
        assert z.l*z.h>0
        cnt+=int(prev.l*z.l<0)
    return cnt
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def eigen(l,X):
    u=[iv(0),iv(1)]
    for m in X:u.append((5-l*m)*u[-1]-u[-2])
    assert u[-1].l<=0<=u[-1].h
    a=u[1:-1]
    d=dot(a,[v*m for v,m in zip(a,X)]).sqrt()
    return [v/d for v in a]
def solve(w,f,X):
    diag=[5-l*w*w for l in X]
    piv=[diag[0]];rhs=[-f[0]]
    for d,v in zip(diag[1:],f[1:]):
        piv.append(d-iv(1)/piv[-1])
        rhs.append(-v+rhs[-1]/piv[-2])
    u=iv(0);out=[]
    for d,z in zip(piv[::-1],rhs[::-1]):
        u=(z+u)/d;out.append(u)
    return out[::-1]
def certify():
    rows=[list(map(int,r.split())) for r in Path('brackets.txt').read_text().splitlines()]
    assert len(rows)==2 and all(len(r)==4 for r in rows) and rows[0][0]<rows[1][0]
    for side,(t,*guesses) in enumerate(rows):
        X=masses(I(t),iv(1));assert len(X)==201
        out=[]
        for j,y in zip((1,18,127),guesses):
            box=I(y-10**190,y+2*10**190)
            assert inertia(I(box.l),X)==j-1 and inertia(I(box.h),X)==j
            out.append(box)
        a,b,c=[v.sqrt() for v in out];delta=4*b-3*a-c
        print("endpoint",side,"detuning times 10^230",delta*10**230,flush=True)
        assert delta.h<0 if side==0 else delta.l>0
        if side==0:upper=out
        else:lower=out
    t=I(rows[0][0],rows[1][0]);X=masses(t,iv(1))
    assert all(m.l*2>S and m.h*2<3*S for m in X)
    # all eigenvalues decrease when t increases (generalized min-max)
    L=[I(l.l,h.h) for l,h in zip(lower,upper)]
    print("t",t,"even base before shifts",t*39/40,"eigenvalues",L,flush=True)
    assert L[1].h*100<275*S and L[2].l*100>501*S
    A,B,C=[eigen(l,X) for l in L]
    a,b,c=[l.sqrt() for l in L]
    def dw(w,u):return -w*dot(u[73:129:2],u[73:129:2])*39/80
    grad=4*dw(b,B)-3*dw(a,A)-dw(c,C)
    print("derivative",grad,flush=True);assert grad.l>0
    @lru_cache(None)
    def field(p,q):
        if (p,q)==(1,0):return B
        if (p,q)==(0,1):return A
        return solve(p*b-q*a,source(p,q),X)
    def source(p,q):
        out=[iv(0)]*len(X)
        for i in range(p+1):
            for j in range(q+1):
                if (i+j)%2==0:continue
                for r in range(p-i+1):
                    for s in range(q-j+1):
                        if (r+s)%2==0:continue
                        x,y,z=field(i,j),field(r,s),field(p-i-r,q-j-s)
                        out=[v+h*k*l for v,h,k,l in zip(out,x,y,z)]
        return out
    V=-dot(C,source(4,3))
    print("normalized projected coefficient",V,flush=True)
    assert V.l*V.h>0
    print("VERIFIED")
if __name__=="__main__":
    if "--propose" in sys.argv:propose()
    certify()
