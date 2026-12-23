"""Original three-site chain, vectorized over phases. Compare with the separatrix."""
import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
def model(m):
    K=5*np.eye(3)-np.eye(3,k=1)-np.eye(3,k=-1)
    l,u=np.linalg.eigh(K/np.sqrt(np.outer(m,m)))
    F=u/np.sqrt(m[:,None]);F*=np.sign(F[0])
    w=l**.5
    B=.75*(2-np.eye(3))*((F**2).T@F**2)/np.outer(w,w)
    return w,F,B
m0=np.array([*[int(v)/1e36 for v in Path('root.txt').read_text().splitlines()[0].split()[:2]],.683])
w0,F0,B0=model(m0)
d=np.array([1.,-2.,1.])
a,b=1.5/w0[:2]
S=d@B0@np.array([a,b,0])
Dm=-.5*(w0*F0[0]**2)@d
gamma=.75*(F0[:,0]*F0[:,1]**2*F0[:,2]).sum()/w0[1]/np.sqrt(w0[0]*w0[2])
rate=gamma*np.sqrt(b*(b+2*a))
def limit(t):
    u=np.tanh(rate*t)**2
    return w0[2]*a*b*u/(2*a+b-b*u)
def run(g,tune=True,rt=2e-10):
    m=m0.copy()
    if tune:m[0]-=g*S/Dm
    w,F,B=model(m)
    phi=np.array([[0,0,0],[1.1,2.4,0],[.5,.9,0],[2.,.3,0]])
    amp=np.array([np.sqrt(3),np.sqrt(3),0])
    Q=amp*np.cos(phi)/w;P=-amp*np.sin(phi)
    U=.25*g*((Q@F.T)**4).sum(axis=1)
    scale=np.sqrt(6/(3+np.sqrt(9+12*U)))
    v=np.stack([Q*scale[:,None],P*scale[:,None]]).ravel()
    def func(t,v):
        Q,P=v.reshape(2,-1,3)
        return np.concatenate((P.ravel(),(-w*w*Q-g*((Q@F.T)**3@F)).ravel()))
    s=np.linspace(0,45,451)
    r=solve_ivp(func,(0,s[-1]/g),v,t_eval=s/g,method='DOP853',rtol=rt,atol=.02*rt)
    assert r.success
    q,p=r.y.T.reshape(len(s),2,-1,3).transpose(1,0,2,3)
    E=.5*((w*q)**2+p**2)
    drift=abs(E.sum(axis=-1)+.25*g*((q@F.T)**4).sum(axis=-1)-3).max()
    out=E[:,:,2]
    print('g, tuned, rtol, max drift, E3 range at s=45, max error vs tuned limit',g,tune,rt,drift,out[-1].min(),out[-1].max(),abs(out-limit(s)[:,None]).max(),flush=True)
    assert drift<3e-6
    return np.c_[s,np.full_like(s,g),np.full_like(s,int(tune)),limit(s),out]
if __name__=='__main__':
    print('Dm,S1,rate,limit(45)',Dm,S,rate,limit(45),flush=True)
    allrows=[run(g) for g in (.04,.02,.01,.005)]
    refined=run(.01,True,2e-12)
    print('max difference at g=.01',abs(refined-allrows[2]).max(),flush=True)
    allrows.append(run(.01,False))
    np.savetxt('transfer.csv',np.vstack(allrows),delimiter=',',header='s,g,tuned,limit,phase1,phase2,phase3,phase4',comments='')

