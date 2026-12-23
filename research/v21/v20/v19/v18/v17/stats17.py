"""Independent double-precision verification and statistics of isolated Dirichlet boxes."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
import csv
from pathlib import Path
out=Path('data');out.mkdir(exist_ok=True)
n=57
def modes(m,full=False):
    return eigh_tridiagonal(5/m,-1/np.sqrt(m[:-1]*m[1:]),eigvals_only=not full)
def triad(m,indices=(0,17,56)):
    e,v=modes(m,True)
    w=np.sqrt(e);ia,ib,ic=indices;a,b,c=w[list(indices)]
    F=v/np.sqrt(m[:,None])
    F*=np.sign(F[0])
    V={(1,0):F[:,ib],(0,1):F[:,ia]}
    def force(p,q):
        return sum(V[i,j]*V[r,s]*V[p-i-r,q-j-s] for i,j in V for r,s in V if (p-i-r,q-j-s) in V)
    gap=np.inf
    for degree in [3,5]:
        for p in range(5):
            q=degree-p
            if 0<=q<=3:
                delta=e-(p*b-q*a)**2
                gap=min(gap,min(abs(delta)))
                V[p,q]=-F@((F.T@force(p,q))/delta)
    C=-F[:,ic]@force(4,3)
    return 4*b-3*a-c,C,gap,w[list(indices)]
def base(t):
    m=np.full(n,1.499);m[1::2]=t;return m
def defect(m):
    a,b,c=np.sqrt(modes(m)[[0,17,56]])
    return 4*b-3*a-c
star=brentq(lambda t:defect(base(t)),1.30,1.31,xtol=5.e-15)
m=base(star);d,C,h,w=triad(m)
print("independent block",star,d,C,h,w*w)
# return to physical standing waves with odd-site amplitude one
def norm(j,t):
    k=np.pi*j/58
    x=np.arange(1,58)
    return np.linalg.norm(np.sqrt(m)*np.sin(x*k)*np.where(x%2,1,(5-1.499*t*t)/(2*np.cos(k))))
a,b,c=w
raw=C*norm(18,b)**4*norm(1,a)**3*norm(1,c)
print("back to raw",raw)
assert abs(raw-574.276906093141)<1.e-6
# exact dimer check in normalized modes, and direct physical scaling
M=1.49
def dimer(t):
    e,U=np.linalg.eigh(np.array([[5/M,-2/np.sqrt(t*M)],[-2/np.sqrt(t*M),5/t]]))
    return np.sqrt(e),U/np.sqrt([M,t])[:,None]
mass=brentq(lambda t:np.diff(dimer(t)[0])[0]-dimer(t)[0][0],.50001,.6,xtol=1.e-15)
w,F=dimer(mass);x,y=(F/F[0]).T
inv=lambda s,z:F@((F.T@z)/(w*w-s*s))
v=y@(6*x*y*inv(3*w[0],x**3)+3*x*x*inv(2*w[0]-w[1],3*x*x*y))
print("dimer",mass,v);assert abs(v-3.344404062875)<1.e-8
# Stratify intentional local sampling vs original iid. Locations by index here apply only in the tuned cube.
rng=np.random.default_rng(69817)
R=12000
for tag in ['tuned','iid']:
    arr=m+rng.uniform(-.0008,.0008,(R,n)) if tag=='tuned' else rng.uniform(.5,1.5,(R,n))
    e=np.array([modes(t) for t in arr])
    np.savez_compressed(out/(tag+'.npz'),e=e)
    if tag=='tuned':
        x=np.abs(4*np.sqrt(e[:,17])-3*np.sqrt(e[:,0])-np.sqrt(e[:,56]))
        r=np.array([triad(t)[:3] for t in arr[:300]])
        print("tuned coefficient and gap extrema",r[:,1:].min(0),r[:,1:].max(0))
        np.savetxt(out/'tuned_vertex.csv',r,delimiter=',',header='signed_defect,normalized_source,intermediate_gap',comments='')
        for s in [1e-4,5e-5,2e-5,1e-5,5e-6,2e-6,1e-6]:print(tag,s,(x<=s).sum())
    else:
        for lo,hi in [(2.75,5.01),(2.83,4.99)]:
            nearest=np.full(R,np.inf);rows=[]
            for idx,E in enumerate(e):
                low=np.where(E<=lo)[0];high=np.where(E>=hi)[0]
                if len(low)<2 or not len(high):continue
                if 4*np.sqrt(E[low[-1]])-3*np.sqrt(E[0])<np.sqrt(E[high[0]])-.01:continue
                a,b=np.triu_indices(len(low),1)
                z=abs((4*np.sqrt(E[b])-3*np.sqrt(E[a]))[:,None]-np.sqrt(E[high])[None,:])
                i,j=np.unravel_index(z.argmin(),z.shape);nearest[idx]=z[i,j]
                if z[i,j]<.01:
                    ids=(a[i],b[i],high[j])
                    d,C,h,w=triad(arr[idx],ids);rows.append([idx,*ids,d,C,h])
            print(tag,lo,hi,'min squared below 2.15',np.sum(e[:,0]<2.15),'events',[(s,int((nearest<s).sum())) for s in [.01,.001,.0001]])
            np.savetxt(out/('subset'+str(lo)+'.csv'),rows,delimiter=',',header='sample,ia,ib,ic,defect,normalized_source,intermediate_gap',comments='')

