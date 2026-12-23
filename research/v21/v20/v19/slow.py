"""Universal reduced ODE checks and quadrature for the limiting ensemble.
No integration of 201 coupled oscillators is used or claimed here."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp,quad
from scipy.special import roots_legendre
import csv
U=2**(1/3);crit=1.5*U**2
from functools import lru_cache
@lru_cache(None)
def leg(n):
    x,w=roots_legendre(n)
    return (x+1)*.5,w*.5
def turning(v):
    if v<crit:return brentq(lambda y:y**3/2-v*y-2,0,2*U+1.e-10)
    if v==crit:return U
    return brentq(lambda y:y**3/2-v*y+2,0,U)
def orbit(y,s,n):
    t,w=leg(n)
    z=np.sin(t*np.pi/2)**2
    P=1+(1-(.25*y**3+s)**2)*z+y**6*z*z/16
    assert min(P)>0
    f=w/np.sqrt(P)
    return y*np.pi*sum(f),y*y*sum(f*z)/sum(f)
def plateau(n):
    J,W=leg(n);res=0.
    for s,edge in [(-1,2*U),(1,U)]:
        for t,w in zip(J,W):
            y=t*edge
            _,mean=orbit(y,s,n)
            res+=w*edge*mean*(2/y**2-s*y)
    return res
def curves():
    rows=[];ts=np.linspace(0,24,1201)
    for v in [-3.,0.,1.5,2.38,2.4,4.]:
        y=turning(v)
        P,R=orbit(y,-1 if v<crit else 1,768)
        def rhs(t,u):return -1j*((v-abs(u)**2)*u+1)
        sol=solve_ivp(rhs,(0,max(P,24)),np.array([0j]),method='DOP853',rtol=5.e-13,atol=2.e-14,dense_output=True)
        assert sol.success
        z=sol.sol(ts)[0];r=abs(z)**2
        drift=max(abs(v*r-r*r/2+2*z.real))
        ret=abs(sol.sol(P)[0]);peak=abs(sol.sol(P/2)[0])**2
        print('orbit ν',v,'T',round(P,8),'mean',round(R,7),'peak',round(peak,7),'max error',max(drift,ret,abs(y*y-peak)))
        assert max(drift,ret,abs(y*y-peak))<1e-6
        rows.extend(zip(np.repeat(v,len(ts)),ts,z.real,z.imag,r))
    with open('orbits.csv','w',newline='') as f:
        o=csv.writer(f);o.writerow(['nu','slow_time','Re','Im','R']);o.writerows(rows)
def ensemble(N,step):
    # interaction representation integrates v exactly; symmetric second order kicks for constant source
    # exact subflows: i z'=1 and i z'=(v-|z|^2)z. Compact detuning domain; compare to that domain's plateau.
    extent=12
    v=-extent+(np.arange(N)+.5)*(2*extent/N)
    z=np.zeros(N,complex);data=[]
    for i in range(round(50/step)+1):
        if i%round(.1/step)==0:data.append([i*step,float(np.mean(abs(z)**2)*2*extent)])
        z-=.5j*step
        z*=np.exp(-1j*step*(v-abs(z)**2))
        z-=.5j*step
    return np.array(data)
if __name__=="__main__":
    print('critical detuning',crit,'maximal envelope integral',13.5*U)
    p=[plateau(n) for n in (80,160,320,640)]
    print("full ensemble plateau",p)
    assert abs(p[-1]-p[-2])<.001
    curves()
    c=ensemble(2000,.01);f=ensemble(4000,.005)
    print("box [-12,12] max paired discrepancy",max(abs(f[:,1]-c[:,1])))
    def avg(v):
        y=turning(v)
        return orbit(y,-1 if v<crit else 1,300)[1]
    L=sum(quad(avg,x,y,epsabs=.00001,epsrel=.00001)[0] for x,y in [(-12,crit),(crit,12)])
    print("box plateau",L,'mean last 10',np.mean(f[-101:,1]))
    np.savetxt('ensemble.csv',np.c_[f,c[:,1],f[:,1]*0+L],delimiter=',',header='s,fine,coarse,plateau',comments='')

