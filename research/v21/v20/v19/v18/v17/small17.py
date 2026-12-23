"""Independent high-precision check of the two smallest broad-window defects."""
import numpy as np,mpmath as mp
mp.mp.dps=120
R=12000;n=57
rng=np.random.default_rng(69817);rng.uniform(-.0008,.0008,(R,n))
samples=rng.uniform(.5,1.5,(R,n))
edges=np.load("data/iid.npz")['e']
def solve(w,f):
    u=[mp.mpf(0),mp.mpf(1)];v=[mp.mpf(0),mp.mpf(0)]
    for mass,y in zip(m,f):
        D=5-mass*w*w;u.append(D*u[-1]-u[-2]);v.append(D*v[-1]-v[-2]+y)
    t=-v[-1]/u[-1]
    return [p*t+q for p,q in zip(u[1:-1],v[1:-1])]
def wave(seed):
    def vec(x):
        u=[mp.mpf(0),mp.mpf(1)]
        for mass in m:u.append((5-mass*x)*u[-1]-u[-2])
        return u
    x=mp.findroot(lambda x:vec(x)[-1],(mp.mpf(float(seed))-.00000001,mp.mpf(float(seed))+.00000001),tol=mp.mpf('1e-100'))
    u=vec(x)[1:-1];norm=mp.sqrt(sum(t*t*s for t,s in zip(u,m)))
    return mp.sqrt(x),[t/norm for t in u]
def force(i,j):
    f=[0]*n
    for p,q in U:
        for x,y in U:
            z=i-p-x,j-q-y
            if z in U:f=[s+r*t*v for s,r,t,v in zip(f,U[p,q],U[x,y],U[z])]
    return f
for row in np.loadtxt('data/subset2.83.csv',skiprows=1,delimiter=','):
    if abs(row[4])>=.001:continue
    ix,i,j,k=map(int,row[:4]);m=[mp.mpf(float(x)) for x in samples[ix]]
    (a,A),(b,B),(c,C)=map(wave,edges[ix,[i,j,k]])
    U={(1,0):B,(0,1):A}
    for d in [3,5]:
        for p in range(5):
            q=d-p
            if 0<=q<=3:U[p,q]=solve(p*b-q*a,force(p,q))
    V=-sum(x*y for x,y in zip(C,force(4,3)))
    print(ix,"detuning",mp.nstr(4*b-3*a-c,22),"V",mp.nstr(V,22),"float diff",mp.nstr(abs(V-float(row[5])),6))
    print("eigenvalues",[mp.nstr(w*w,12) for w in [a,b,c]])
