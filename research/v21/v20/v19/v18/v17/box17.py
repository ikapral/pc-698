"""Outward intervals for the 57-site Dirichlet box. mpmath.iv, elementary operations."""
from mpmath import iv,mp
iv.dps=320;mp.dps=320
n=57;M=iv.mpf("1.499")
def modes(m,t=iv):
    A=t.mpf('1.499')
    def pair(j):
        z=t.cos(t.pi*j/58)
        h=5*(A+m)
        r=t.sqrt(h*h-4*A*m*(25-4*z*z))
        return [t.sqrt((h+s*r)/(2*A*m)) for s in [-1,1]]
    a,c=pair(1);b=pair(18)[0]
    return a,b,c
def detune(m,t=iv):
    a,b,c=modes(m,t);return 4*b-3*a-c
root=mp.findroot(lambda x:detune(x,mp),('1.30','1.31'))
D=10**260
left=int(root*D)-1;right=left+3
low=iv.mpf(left)/D;hi=iv.mpf(right)/D
assert (detune(low)*detune(hi)).b<0
m=iv.mpf([left,right])/D
a,b,c=modes(m)
def dw(w):
    # derivative w.r.t. common mass m at the even sites
    return w*(5-M*w*w)/(2*(2*M*m*w*w-5*(M+m)))
grad=4*dw(b)-3*dw(a)-dw(c)
print("bracket",left,right,"denominator",D)
def report(k,x):
    print(k,iv.nstr(x,20))
report("a^2",a*a);report("b^2",b*b);report("c^2",c*c);report("derivative",grad)
assert (b*b).b<iv.mpf('2.75') and (a*a).b<iv.mpf('2.75') and (c*c).a>iv.mpf('5.01') and abs(grad).a>0
def vec(w,j):
    k=iv.pi*j/58
    z=(5-M*w*w)/(2*iv.cos(k))
    return [iv.sin(k*i)*(1 if i%2 else z) for i in range(1,n+1)]
def solve(w,f):
    diag=[5-(M if i%2 else m)*w*w for i in range(1,n+1)]
    # solve Lx=-f by shooting with x0=0, x1=t. x_{i+1}=diag_i*x_i-x_{i-1}+f_i.
    u=[iv.mpf(0),iv.mpf(1)];v=[iv.mpf(0),iv.mpf(0)]
    for d,y in zip(diag,f):
        u.append(d*u[-1]-u[-2]);v.append(d*v[-1]-v[-2]+y)
    assert abs(u[-1]).a>0
    t=-v[-1]/u[-1]
    return [p*t+q for p,q in zip(u[1:-1],v[1:-1])],u[-1]
U={(1,0):vec(b,18),(0,1):vec(a,1)}
def src(p,q):
    f=[iv.mpf(0) for _ in range(n)]
    for i,j in U:
        for x,y in U:
            z=p-i-x,q-j-y
            if z in U:
                f=[s+r*t*v for s,r,t,v in zip(f,U[i,j],U[x,y],U[z])]
    return f
for degree in [3,5]:
    for p in range(5):
        q=degree-p
        if not 0<=q<=3:continue
        U[p,q],det=solve(p*b-q*a,src(p,q))
        report((p,q),det)
V=-sum(x*y for x,y in zip(src(4,3),vec(c,1)))
report('projected coefficient',V)
assert V.a>iv.mpf('574.2769') and V.b<iv.mpf('574.27692')
assert grad.a>iv.mpf('.30103') and grad.b<iv.mpf('.30105')
assert abs(V).a>0
# Six-wave periodic test 4a=2c.
M=iv.mpf('1.49');z=iv.mpf('3.25')
m=M*(z-iv.sqrt(z*z-4))/2
assert m.a>iv.mpf('.5') and m.b<iv.mpf('1.5')
a=iv.sqrt((M+m)/(M*m));c=2*a
report("six-wave mass",m);report("a^2",a*a);report("c^2",c*c)
def pol(w):return [iv.mpf(1),(5-M*w*w)/2]
n=2;U={(1,0):pol(a),(0,1):pol(c)}
for p,q in [(1,2),(2,1),(3,0)]:
    w=p*a-q*c
    A=5-M*w*w;B=5-m*w*w;det=A*B-4
    report((p,q),det);assert abs(det).a>0
    x,y=src(p,q)
    U[p,q]=[-(B*x+2*y)/det,-(2*x+A*y)/det]
V=-sum(x*y for x,y in zip(src(4,1),pol(c)))
report('six-wave vertex',V);assert abs(V).a>0

assert V.a>iv.mpf('3.34440406287') and V.b<iv.mpf('3.34440406288')
