"""Period, waiting-time law and generator of inputs for flow.cpp."""
import os,sys,subprocess
from pathlib import Path
import numpy as np
from scipy.special import ellipkm1
from scipy.optimize import brentq
from scipy.integrate import quad
root=Path(__file__).resolve().parent
os.chdir(root/'v21'/'v20')
sys.path.insert(0,str(Path.cwd()))
from transfer import a,b,w0 as w,F0,m0,model,S,gamma,Dm,rate
os.chdir(root)
L=b/2
C=32*gamma*np.sqrt(L)*(a+L)**1.5/a
def period(delta):
    d=abs(delta)
    def f(x):return 4*gamma*x*np.sqrt((a+L+x)/(L+x))
    rm=brentq(lambda x:f(x)+d,-L*.9999999,0,xtol=1.e-30)
    rp=brentq(lambda x:f(x)-d,0,1,xtol=1.e-30)
    r=L+rm;t=L+rp;v=-a-rm-rp
    assert v<0<r<=t
    p=ellipkm1((-v)*(rp-rm)/(t*(r-v)))/(gamma*np.sqrt(t*(r-v)))
    def leg(E):
        return quad(lambda u:1/(2*gamma*np.sqrt((t-r*np.sin(u)**2)*(r*np.sin(u)**2-v))),0,np.arcsin(np.sqrt(E/(r*w[2]))),epsabs=1.e-11)[0]
    return p,leg(.5),leg(.2),r*w[2]
def simulate():
    runs=[];inputs=[]
    for g in [.02,.01,.005,.0025]:
        for j,delta in enumerate([.008,S,.024]):
            m=m0.copy();m[0]+=g*(delta-S)/Dm
            om,F,_=model(m)
            for k,phi in enumerate([[0,0,0],[1.1,2.4,0],[.5,.9,0],[2.,.3,0]]):
                amp=np.array([np.sqrt(3),np.sqrt(3),0])
                q=amp*np.cos(phi);v=-amp*np.sin(phi)
                U=.25*g*((q/om@F.T)**4).sum()
                scale=np.sqrt(6/(3+np.sqrt(9+12*U)))
                for dt in [.04,.02]:
                    i=len(runs);runs.append([g,j,k,dt])
                    inputs.append(' '.join(map(str,[i,g,dt,1100,*om,*F.ravel(),*(q*scale),*(v*scale)])))
    path=root/('flow.exe' if os.name=='nt' else 'flow')
    r=subprocess.run([str(path)],input='\n'.join(inputs)+'\n',text=True,check=True,capture_output=True)
    table=np.loadtxt(r.stdout.splitlines())
    assert len(table)==17*len(runs)
    data=table.reshape(len(runs),17,4);tm=data[:,:,2]
    assert np.all(data[:,:,0]==np.arange(len(runs))[:,None]) and np.all(data[:,:,1]==np.arange(17))
    records=[]
    for i,(g,j,k,dt) in enumerate(runs):
        delta=[.008,S,.024][j]
        P,t1,t2,_=period(delta)
        records.append([g,delta,k,dt,P,t1,t2,data[i,-1,3],*tm[i]])
    np.savetxt('events.csv',np.array(records),delimiter=',',header='g,delta,phase,dt,P,H,L,drift,'+','.join('s%d'%i for i in range(17)),comments='')
    print('sampled drift by dt',data[::2,:,3].max(),data[1::2,:,3].max(),'max difference event times',abs(tm[::2]-tm[1::2]).max())
    for g in [.02,.01,.005,.0025]:
        d=np.array([r for r in records if r[0]==g and r[3]==.02])
        up=d[:,8::2];dn=d[:,9::2]
        periods=np.diff(up,axis=1)
        err=np.maximum(abs(dn-up[:,:-1]-(d[:,4]-d[:,5]-d[:,6])[:,None]),abs(up[:,1:]-dn-(d[:,5]+d[:,6])[:,None]))
        print('g',g,'max single wait error',err.max(),'max period error',abs(periods-d[:,4,None]).max(),'max last event error',abs(up[:,-1]-d[:,5]-8*d[:,4]).max(),'corr12',np.corrcoef(periods[:,0],periods[:,1])[0,1])
if __name__=='__main__':
    print('rate and C',rate,C)
    v=np.geomspace(1e-14,.03,300)
    z=np.array([[d,*period(d),np.log(C/d)/rate] for d in v])
    np.savetxt('period.csv',z,delimiter=',',header='delta,period,H,L,peak,asymptotic',comments='')
    for d in [.024,S,.008,1e-4,1e-8,1e-12]:
        p=period(d);print('delta',d,'P,H,L,peak',*p,'excess',p[0]-np.log(C/d)/rate)
    assert abs(period(S)[0]-84.70951750134)<1e-8
    assert abs(z[0,1]-z[0,-1])<1e-8
    simulate()
