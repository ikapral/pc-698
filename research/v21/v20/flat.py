"""Contraction certificate. Use --propose (mpmath) only to regenerate rational input."""
from v19.witness import I,iv,S
from pathlib import Path
import sys
n=5
class Jet:
    def __init__(self,x,v=None):
        self.x=iv(x)
        self.v=[iv(0)]*n if v is None else v
    def __neg__(a):return Jet(-a.x,[-u for u in a.v])
    def __add__(a,b):
        b=jet(b)
        return Jet(a.x+b.x,[u+v for u,v in zip(a.v,b.v)])
    __radd__=__add__
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        b=jet(b)
        return Jet(a.x*b.x,[u*b.x+a.x*v for u,v in zip(a.v,b.v)])
    __rmul__=__mul__
    def __truediv__(a,b):
        b=jet(b)
        c=a.x/b.x
        return Jet(c,[(u-c*v)/b.x for u,v in zip(a.v,b.v)])
def jet(x):return x if isinstance(x,Jet) else Jet(x)
def fun(a,b,*w,extra=False):
    m=[a,b,(0*a+683)/1000]
    eq=[];F=[];norm=[]
    for y in w:
        z=0*a+1
        t=0*a
        f=[]
        for r in m:
            f.append(z)
            t,z=z,(5-y*y*r)*z-t
        eq.append(z)
        F.append(f);norm.append(sum(r*x*x for r,x in zip(m,f)))
    d=[1,-2,1]
    B=[[3*(1 if i==j else 2)*sum(x*x*y*y for x,y in zip(F[i],F[j]))/(4*norm[i]*norm[j]*w[i]*w[j]) for j in range(3)] for i in range(3)]
    p=[sum(u*v for u,v in zip(row,d)) for row in B]
    if extra:return F,norm,p
    return eq+[w[0]-2*w[1]+w[2],sum(u*v for u,v in zip(p,d))]
T=10**36
if '--propose' in sys.argv:
    import mpmath as mp
    mp.mp.dps=70
    y=mp.findroot(fun,(.74418,.68492,2.2609,2.6482,3.0356))
    A=mp.inverse(mp.mp.jacobian(fun,y))
    Path('root.txt').write_text(''.join(' '.join(str(int(t*T)) for t in row)+'\n' for row in [y,*[A[i,:] for i in range(n)]]))
def verify():
    x,*A=[[I(int(s)*(S//T)) for s in r.split()] for r in Path('root.txt').read_text().splitlines()]
    assert len(x)==len(A)==5 and all(len(r)==5 for r in A)
    rad=S//10**18
    box=[u+I(-rad,rad) for u in x]
    assert all(S//2<u.l<=u.h<3*S//2 for u in box[:2])
    assert 0<box[2].l<box[2].h<box[3].l<box[3].h<box[4].l
    M=fun(*[Jet(u,[iv(int(i==j)) for j in range(n)]) for i,u in enumerate(box)])
    def ab(v):return max(abs(v.l),abs(v.h))
    def dot(u,v):return sum(r*s for r,s in zip(u,v))
    L=max(sum(ab(iv(int(i==j))-dot(r,[u.v[j] for u in M])) for j in range(n)) for i,r in enumerate(A))
    e=max(ab(dot(r,fun(*x))) for r in A)
    print('center and radius = integers / 1e36',*[u.l*T//S for u in x],rad*T//S)
    print('contraction bound',L/S,'center correction bound',e/S)
    assert 2*L<S and 2*e<rad
    F,N,p=fun(*box,extra=True)
    u,v,w=box[2:]
    C=sum(x*y*y*z for x,y,z in zip(*F))/((N[0]*N[2]).sqrt()*N[1])
    gamma=3*C/(4*v*(u*w).sqrt())
    J=iv(3)/(2*u);K=iv(3)/(2*v)
    shift=p[0]*J+p[1]*K
    rate=gamma*(K*(K+2*J)).sqrt()
    Dm=-(u/N[0]-2*v/N[1]+w/N[2])/2
    print('derivative wrt m1',Dm)
    assert Dm.l>0 and gamma.l>0 and shift.l>0
    print('box',box,'C',C,'Gamma',gamma,'Bd',p)
    print('a,b,S1,rate,E3inf',J,K,shift,rate,w*K/2)
    print('COLD TRANSFER CERTIFICATE PASSED')
if __name__=='__main__':verify()


