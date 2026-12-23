"""Independent check by ordered trees, high-precision arithmetic and direct Sturm eliminations."""
from itertools import permutations
from functools import lru_cache
import mpmath as mp
import numpy as np
mp.mp.dps=60
M=mp.mpf("1.499");m=mp.mpf("1.31")
A=mp.matrix([[5/M,-2/mp.sqrt(M*m)],[-2/mp.sqrt(M*m),5/m]])
spec,V=mp.eigsy(A)
a,c=map(mp.sqrt,spec);b=(c+3*a)/4
k=mp.acos(mp.sqrt((5-M*b*b)*(5-m*b*b))/2)
waves={'P':(b,k),'Q':(b,-k),'A':(-a,mp.mpf(0))}
def L(w,k):return mp.matrix([[5-M*w*w,-2*mp.cos(k)],[-2*mp.cos(k),5-m*w*w]])
def mode(w,k):
    _,_,Vh=mp.svd(L(w,k))
    return (mp.mpf(1),Vh[1,1]/Vh[1,0])
@lru_cache(None)
def trees(n):
    if n==1:return (None,)
    return tuple((A,B,C) for i in range(1,n-1,2) for j in range(1,n-i,2)
                 for A in trees(i) for B in trees(j) for C in trees(n-i-j))
@lru_cache(None)
def size(t):return 1 if t is None else sum(size(x) for x in t)
@lru_cache(None)
def term(t,word):
    if t is None:
        w,p=waves[word]
        return (w,p,mode(w,p))
    start=0;w=p=0;v0=v1=1
    for z in t:
        wi,ki,u=term(z,word[start:start+size(z)]);start+=size(z)
        w+=wi;p+=ki;v0*=u[0];v1*=u[1]
    if len(word)==7:
        assert abs(w-c)<mp.mpf('1e-50') and abs(p)<mp.mpf('1e-50')
        return (-v0,-v1)
    return w,p,tuple(mp.lu_solve(L(w,p),mp.matrix([-v0,-v1])))
words=set(map(''.join,permutations("PPQQAAA")))
v=mode(c,0)
ans=mp.fsum(x*v[0]+y*v[1] for tr in trees(7) for w in words for x,y in [term(tr,w)])
print("ordered shapes",len(trees(7)),"words",len(words),"total",len(words)*len(trees(7)))
print("explicit sum",ans)
assert mp.mpf("779.190913842477") < ans < mp.mpf("779.190913842478")
# Check rounded Sturm comparisons for independent samples on the continuous mass interval.
rng=np.random.default_rng(16)
for a in [2.75,2.83]:
    masses=rng.uniform(.5,1.5,(256,2048));Z=5-a*masses
    def sturm(sign):
        prev=np.full(Z.shape[1],np.inf);idx=np.zeros(Z.shape[1],dtype=int)
        for t in Z:
            y=t-1/prev if sign==0 else sign*(np.ceil(sign*200*t)+np.ceil(-sign*200/prev))/200
            if sign:y[y==0]=sign/200
            idx+=y<0;prev=y
        return idx
    i,j,k=map(sturm,[1,0,-1])
    assert np.all(i<=j) and np.all(j<=k)
    print(a,i.mean(),j.mean(),k.mean())

# Separate test for the non-number-conserving resonance.
M=mp.mpf('1.4')
def residual(m):
    H=mp.matrix([[5/M,-2/mp.sqrt(M*m)],[-2/mp.sqrt(M*m),5/m]])
    s,_=mp.eigsy(H)
    return 3*mp.sqrt(s[1])-5*mp.sqrt(s[0])
m=mp.findroot(residual,(mp.mpf('.78'),mp.mpf('.82')))
H=mp.matrix([[5/M,-2/mp.sqrt(M*m)],[-2/mp.sqrt(M*m),5/m]])
a,c=map(mp.sqrt,mp.eigsy(H)[0])
waves={'P':(a,0),'A':(-c,0)}
words=set(map(''.join,permutations("PPPPPAA")))
v=mode(c,0)
term.cache_clear()
ans=mp.fsum(x*v[0]+y*v[1] for tr in trees(7) for w in words for x,y in [term(tr,w)])
print("unequal multiplicities",m,"terms",len(words)*len(trees(7)),"sum",ans)
assert mp.mpf("-0.820852758415") < ans < mp.mpf("-0.820852758414")

