"""Stationary limiting orbit and finite-chain lag tests. Use only masses of the untuned example."""
import os,sys
from pathlib import Path
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
import numpy as np
import csv
root=Path(__file__).resolve().parent
os.chdir(root/'v20')
sys.path.insert(0,str(root/'v20'))
from transfer import a,b,w0 as w,F0 as F,S,gamma
os.chdir(root)
# qdot^2 = q f(q). Factor f using the first turning point to avoid endpoint cancellation.
f=np.polynomial.Polynomial([a,1])*np.polynomial.Polynomial([b,-2])**2*4*gamma**2-np.polynomial.Polynomial([0,S**2])
r=brentq(f,0,b/2,xtol=1.e-15)
p,res=divmod(f,np.polynomial.Polynomial([r,-1]))
assert abs(res(0))<1e-14 and r<b/2
u=lambda z:2/np.sqrt(p(r*np.sin(z)**2))
duration=lambda z:quad(u,0,z,epsabs=1e-12,epsrel=1e-12)[0]
P=2*duration(np.pi/2);h=P/4
cut=w[2]*r*np.sin(brentq(lambda z:duration(z)-h,0,np.pi/2))**2
def kernel(i,j):
    mat=np.bincount((2*i+j).ravel(),minlength=4).reshape(2,2)
    return mat/mat.sum(axis=1,keepdims=True)
def stats(x):
    low,mid,high=(x>cut).astype(int)
    a0=kernel(low,mid);a1=kernel(mid,high);a2=kernel(low,high)
    d=np.abs(a0@a1-a2).sum(axis=1)/2
    table=np.bincount((4*low+2*mid+high).ravel(),minlength=8).reshape((2,2,2))/low.size
    mi=0.
    for i,j,k in np.ndindex(2,2,2):
        t=table[i,j,k]
        if t>0:mi+=t*np.log2(t*table[:,j,:].sum()/(table[i,j,:].sum()*table[:,j,k].sum()))
    return [*a0.ravel(),*a1.ravel(),*a2.ravel(),*d,mi]
def run(g,rtol=3e-9):
    phases=np.array([[0,0,0],[1.1,2.4,0],[.5,.9,0],[2.,.3,0]])
    amp=np.array([np.sqrt(3),np.sqrt(3),0])
    Q=amp*np.cos(phases)/w;V=-amp*np.sin(phases)
    U=.25*g*((Q@F.T)**4).sum(axis=1)
    scale=np.sqrt(6/(3+np.sqrt(9+12*U)))
    state=np.stack([Q*scale[:,None],V*scale[:,None]]).ravel()
    def rhs(t,x):
        q,p=x.reshape(2,-1,3)
        return np.concatenate([p.ravel(),(-w*w*q-g*((q@F.T)**3@F)).ravel()])
    n=4096
    s=(np.arange(6*n//4)+.5)*P/n
    sol=solve_ivp(rhs,(0,1.5*P/g),state,method='DOP853',rtol=rtol,atol=.02*rtol,t_eval=s/g)
    assert sol.success
    q,v=sol.y.T.reshape(len(s),2,-1,3).transpose(1,0,2,3)
    E=.5*((w*q)**2+v**2)
    drift=abs(E.sum(axis=-1)+.25*g*((q@F.T)**4).sum(axis=-1)-3).max()
    assert drift<1.e-5
    EE=E[:,:,2]
    x=np.array([EE[i:i+n] for i in [0,n//4,n//2]])
    result=stats(x)
    print(g,rtol,'drift',drift,'two TV errors and bit',result[-3:],flush=True)
    return [g,rtol,drift,*result]
if __name__=='__main__':
    print('r,period,lag,energy_cut',r,P,h,cut,flush=True)
    ref=np.arange(4096)/4096+.5/4096
    vals=stats(np.array([2*cut*(np.cos(2*np.pi*(ref+j/4))<0) for j in range(3)]))
    assert np.allclose(vals[-3:],[.5,.5,1.])
    with open('test.csv','w',newline='') as fn:
        writer=csv.writer(fn)
        writer.writerow(['g','rtol','drift']+[m+str(i)+str(j) for m in ['P01','P12','P02'] for i in range(2) for j in range(2)]+['TV0','TV1','bits'])
        writer.writerow([0,0,0,*vals])
        for g,rt in [(.04,3e-9),(.02,3e-9),(.01,3e-9),(.04,3e-11)]:
            writer.writerow(run(g,rt))
            fn.flush()
