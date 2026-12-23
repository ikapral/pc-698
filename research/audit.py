"""Independent arithmetic and table checks. The integral uses the original polynomial."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from cycles import gamma,a,b,w,period,S,rate
for delta in [.008,S,.024]:
    P,h,l,pk=period(delta)
    f=lambda q:4*gamma**2*(b-2*q)**2*(a+q)-delta**2*q
    r=brentq(f,0,b/2,xtol=1.e-15)
    assert abs(r*w[2]-pk)<1.e-10
    def F(q):
        return quad(lambda t:2*np.sqrt(r)*np.cos(t)/np.sqrt(f(r*np.sin(t)**2)),0,np.arcsin(np.sqrt(q/r)),epsabs=1e-10)[0]
    err=max(abs(2*F(r)-P),abs(F(.5/w[2])-h),abs(F(.2/w[2])-l))
    print('independent quadrature max error',delta,err)
    assert err<1.e-7
data=np.loadtxt('events.csv',delimiter=',',skiprows=1)
assert data.shape==(96,25) and np.all(np.diff(data[:,8:],axis=1)>0)
for i in range(0,len(data),2):
    assert np.array_equal(data[i,:3],data[i+1,:3])
assert np.max(abs(data[::2,8:]-data[1::2,8:]))<.0013
assert np.max(data[:,7])<2.3e-8
q=np.loadtxt('forecast.csv',delimiter=',',skiprows=1)
for g,base,first,*_ in q:
    z=data[(data[:,3]==.02)&(data[:,0]==g)]
    assert len(z)==12
    t=z[:,8::2]
    assert np.isclose(base,max(abs(t[:,-1]-(t[:,0]+8*z[:,4]))))
    assert np.isclose(first,max(abs(t[:,-1]-(t[:,1]+7*(t[:,1]-t[:,0])))))
    print('factor',g,base/first)
print('exponents: phase drift powers',16-2*7,(40-2*17)/3)
assert 2.2*(4*.0015/.021)**(2/3)>.95
print('checks passed')
